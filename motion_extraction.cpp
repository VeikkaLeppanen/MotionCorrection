#include "motion_extraction.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
// ─── Simple CSV parser ────────────────────────────────────────────────────────
// Returns a vector of rows, each row is a vector of strings.
static std::vector<std::vector<std::string>> parseCSV(const std::string& path)
{
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open file: " + path);

    std::vector<std::vector<std::string>> rows;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::vector<std::string> cols;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) {
            // Trim whitespace
            size_t s = cell.find_first_not_of(" \t\r\n");
            size_t e = cell.find_last_not_of(" \t\r\n");
            cols.push_back(s == std::string::npos ? "" : cell.substr(s, e - s + 1));
        }
        rows.push_back(cols);
    }
    return rows;
}

// Build a column-name → index map from the header row
static std::map<std::string, int> headerMap(const std::vector<std::string>& hdr)
{
    std::map<std::string, int> m;
    for (int i = 0; i < (int)hdr.size(); ++i) m[hdr[i]] = i;
    return m;
}

// ─── Debug helpers ────────────────────────────────────────────────────────────

// Extract rotation angle (degrees) from a 4×4 rigid-body matrix.
static float rotAngleDeg(const Mat4& m)
{
    // trace of R = 1 + 2*cos(θ)
    float trace = m[0][0] + m[1][1] + m[2][2];
    float cosA  = (trace - 1.f) * 0.5f;
    cosA = std::max(-1.f, std::min(1.f, cosA));
    return std::acos(cosA) * 180.f / (float)M_PI;
}

// Dot product of the rotation parts of two Mat4 (measure of similarity).
static float rotDot(const Mat4& A, const Mat4& B)
{
    float d = 0.f;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            d += A[r][c] * B[r][c];
    return d;   // 9 = identical, lower = more different
}

// ─── Matrix helpers ───────────────────────────────────────────────────────────

void MotionExtractor::fixRotation(Mat4& m)
{
    // Re-orthogonalise the rotation block via Gram-Schmidt on the columns.
    double c0[3] = { m[0][0], m[1][0], m[2][0] };
    double c1[3] = { m[0][1], m[1][1], m[2][1] };
    double c2[3] = { m[0][2], m[1][2], m[2][2] };

    // Normalise c0
    double n0 = std::sqrt(c0[0]*c0[0] + c0[1]*c0[1] + c0[2]*c0[2]);
    if (n0 > 1e-10) { c0[0] /= n0; c0[1] /= n0; c0[2] /= n0; }

    // c1 = c1 - (c1·c0)*c0, then normalise
    double d01 = c1[0]*c0[0] + c1[1]*c0[1] + c1[2]*c0[2];
    c1[0] -= d01*c0[0]; c1[1] -= d01*c0[1]; c1[2] -= d01*c0[2];
    double n1 = std::sqrt(c1[0]*c1[0] + c1[1]*c1[1] + c1[2]*c1[2]);
    if (n1 > 1e-10) { c1[0] /= n1; c1[1] /= n1; c1[2] /= n1; }

    // c2 = c0 × c1 (right-handed, det = +1)
    c2[0] = c0[1]*c1[2] - c0[2]*c1[1];
    c2[1] = c0[2]*c1[0] - c0[0]*c1[2];
    c2[2] = c0[0]*c1[1] - c0[1]*c1[0];

    // Write back
    m[0][0]=(float)c0[0]; m[1][0]=(float)c0[1]; m[2][0]=(float)c0[2];
    m[0][1]=(float)c1[0]; m[1][1]=(float)c1[1]; m[2][1]=(float)c1[2];
    m[0][2]=(float)c2[0]; m[1][2]=(float)c2[1]; m[2][2]=(float)c2[2];

    // Enforce last row
    m[3][0] = m[3][1] = m[3][2] = 0.f;  m[3][3] = 1.f;
}

// ─── Registration JSON parser ─────────────────────────────────────────────────
// Parses "mesh_to_tool_transform" from a SUBJECT_registration.json without
// any external JSON library.  The array must be a 4×4 row-major list-of-lists
// of numbers, exactly as written by the registration tool.

bool MotionExtractor::loadRegistration(const std::string& jsonPath)
{
    std::cout << "[R] Loading registration: " << jsonPath << "\n";

    std::ifstream f(jsonPath);
    if (!f) {
        std::cerr << "ERROR: Cannot open registration file: " << jsonPath << "\n";
        return false;
    }

    // Read entire file
    std::string src((std::istreambuf_iterator<char>(f)),
                     std::istreambuf_iterator<char>());

    // Find "mesh_to_tool_transform"
    const std::string key = "\"mesh_to_tool_transform\"";
    auto kpos = src.find(key);
    if (kpos == std::string::npos) {
        std::cerr << "ERROR: Key 'mesh_to_tool_transform' not found in " << jsonPath << "\n";
        return false;
    }

    // Find the opening '[' of the outer array after the key
    auto outer_open = src.find('[', kpos + key.size());
    if (outer_open == std::string::npos) {
        std::cerr << "ERROR: Could not find opening '[' for mesh_to_tool_transform.\n";
        return false;
    }

    // Collect all numbers between outer_open and the matching outer ']'
    // by scanning for numeric tokens (handles nested '[' and ']' fine)
    std::vector<double> vals;
    int depth = 0;
    for (std::size_t i = outer_open; i < src.size(); ++i) {
        char c = src[i];
        if (c == '[') { ++depth; continue; }
        if (c == ']') {
            --depth;
            if (depth == 0) break;
            continue;
        }
        // Try to parse a number starting here
        if (std::isdigit(c) || c == '-' || c == '+') {
            std::size_t end = i;
            // Consume the full token (digits, '.', 'e', 'E', '+', '-')
            while (end < src.size() &&
                   (std::isdigit(src[end]) || src[end] == '.' ||
                    src[end] == 'e' || src[end] == 'E' ||
                    src[end] == '+' || src[end] == '-'))
                ++end;
            try {
                vals.push_back(std::stod(src.substr(i, end - i)));
            } catch (...) {}
            i = end - 1;  // loop will ++i
        }
    }

    if (vals.size() != 16) {
        std::cerr << "ERROR: Expected 16 values in mesh_to_tool_transform, got "
                  << vals.size() << ".\n";
        return false;
    }

    // Fill row-major into Mat4
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            meshToTool_[r][c] = static_cast<float>(vals[r * 4 + c]);

    hasMeshToTool_ = true;

    std::cout << "   mesh_to_tool_transform loaded:\n";
    for (int r = 0; r < 4; ++r) {
        std::cout << "     [";
        for (int c = 0; c < 4; ++c)
            std::cout << std::setw(12) << std::fixed << std::setprecision(6)
                      << meshToTool_[r][c] << (c < 3 ? ", " : "");
        std::cout << " ]\n";
    }
    return true;
}

// ─── Step 1: Load tracking CSV ────────────────────────────────────────────────

bool MotionExtractor::loadTracking(const std::string& path)
{
    std::cout << "[1] Loading tracking CSV: " << path << "\n";
    samples_.clear();

    std::vector<std::vector<std::string>> rows;
    try { rows = parseCSV(path); }
    catch (const std::exception& e) { std::cerr << "ERROR: " << e.what() << "\n"; return false; }

    if (rows.empty()) { std::cerr << "ERROR: Empty file.\n"; return false; }

    auto col = headerMap(rows[0]);

    bool hasQuatW = col.count("quat_w") > 0;
    if (!col.count("sequence_number") || !col.count("status") ||
        !col.count("tool_name") || !col.count("pos_x")) {
        std::cerr << "ERROR: Missing expected columns in tracking CSV.\n";
        return false;
    }

    int loaded = 0, skipped = 0;
    for (int i = 1; i < (int)rows.size(); ++i) {
        const auto& r = rows[i];
        if ((int)r.size() <= col.at("pos_z")) continue;

        std::string status   = r[col.at("status")];
        std::string toolname = r[col.at("tool_name")];
        for (auto& ch : status)   ch = (char)std::toupper(ch);
        for (auto& ch : toolname) ch = (char)std::toupper(ch);

        // Only use SUBJECT rows; skip everything else
        if (toolname != "SUBJECT") continue;
        if (status   != "OK")      { ++skipped; continue; }

        long long seq = std::stoll(r[col.at("sequence_number")]);
        long long ts  = col.count("timestamp_us") ? std::stoll(r[col.at("timestamp_us")]) : 0LL;

        double px = std::stod(r[col.at("pos_x")]);
        double py = std::stod(r[col.at("pos_y")]);
        double pz = std::stod(r[col.at("pos_z")]);
        double qw, qx, qy, qz;
        if (hasQuatW) {
            qw = std::stod(r[col.at("quat_w")]);
            qx = std::stod(r[col.at("quat_x")]);
            qy = std::stod(r[col.at("quat_y")]);
            qz = std::stod(r[col.at("quat_z")]);
        } else {
            qw = std::stod(r[col.at("quat_a")]);
            qx = std::stod(r[col.at("quat_b")]);
            qy = std::stod(r[col.at("quat_c")]);
            double sq = 1.0 - qw*qw - qx*qx - qy*qy;
            qz = sq > 0 ? std::sqrt(sq) : 0.0;
        }

        // Build matrix using aux_math quaternionAndTranslation2Transformation
        // Convention: q = {w, x, y, z}, t = {tx, ty, tz}
        float q[4] = { (float)qw, (float)qx, (float)qy, (float)qz };
        float t[3] = { (float)px, (float)py, (float)pz };
        Mat4 mat;
        quaternionAndTranslation2Transformation(q, t, mat.data);
        mat[3][0] = mat[3][1] = mat[3][2] = 0.f;  mat[3][3] = 1.f;

        // ── Sign selection / continuity correction for quat_z ─────────────────
        // The CSV reconstructs quat_z as sqrt(1-w²-x²-y²) which is always ≥ 0.
        // For the first sample, QUAT_Z_SIGN (set in motion_extraction.h) sets
        // the initial sign:  +1 = positive, -1 = negative, 0 = keep positive.
        // For all subsequent samples the sign is chosen automatically by
        // picking whichever is more consistent with the previous sample.
        {
            float qNeg[4] = { q[0], q[1], q[2], -q[3] };
            Mat4 matNeg;
            quaternionAndTranslation2Transformation(qNeg, t, matNeg.data);
            matNeg[3][0] = matNeg[3][1] = matNeg[3][2] = 0.f;  matNeg[3][3] = 1.f;

            if (samples_.empty()) {
                // First sample: use QUAT_Z_SIGN to set the initial sign
                if (QUAT_Z_SIGN == -1) mat = matNeg;
                // QUAT_Z_SIGN == +1 or 0: keep mat as-is (positive)
            } else {
                // Subsequent samples: auto-continuity
                float dPos = rotDot(samples_.back().T, mat);
                float dNeg = rotDot(samples_.back().T, matNeg);
                if (dNeg > dPos) mat = matNeg;
            }
        }

        TrackingSample s;
        s.timestamp_us    = ts;
        s.sequence_number = seq;
        s.T = mat;
        samples_.push_back(s);
        ++loaded;
    }

    std::cout << "   SUBJECT samples loaded: " << loaded << "\n";
    std::cout << "   Non-OK SUBJECT rows skipped: " << skipped << "\n";
    if (samples_.empty()) { std::cerr << "ERROR: No valid SUBJECT samples.\n"; return false; }

    // ── Detect quaternion sign flips between consecutive samples ──────────────
    // q and -q represent the same rotation, but the element-wise median filter
    // will average them incorrectly if the sign flips mid-window.
    int flipCount = 0;
    for (int i = 1; i < (int)samples_.size(); ++i) {
        // dot product of consecutive rotation matrices: if negative, sign flipped
        float d = rotDot(samples_[i-1].T, samples_[i].T);
        if (d < 0.f) {
            ++flipCount;
            std::cout << "   [WARN] Quaternion sign flip between samples "
                      << i-1 << " (seq=" << samples_[i-1].sequence_number
                      << ") and " << i << " (seq=" << samples_[i].sequence_number
                      << ")  rotDot=" << d << "\n";
        }
    }
    if (flipCount == 0)
        std::cout << "   No quaternion sign flips detected.\n";
    else
        std::cout << "   Total sign flips: " << flipCount
                  << "  — these will corrupt the median filter!\n";

    return true;
}

// ─── Step 2: Load trigger file ────────────────────────────────────────────────

bool MotionExtractor::loadTriggers(const std::string& path)
{
    std::cout << "[2] Loading trigger file: " << path << "\n";
    triggers_.clear();

    std::ifstream f(path);
    if (!f) { std::cerr << "ERROR: Cannot open trigger file: " << path << "\n"; return false; }

    std::string line;
    while (std::getline(f, line)) {
        // Trim
        size_t s = line.find_first_not_of(" \t\r\n");
        if (s == std::string::npos) continue;
        line = line.substr(s);
        // Try to parse as integer
        try {
            long long v = std::stoll(line);
            triggers_.push_back(v);
        } catch (...) {
            // non-numeric line (header, comment) — skip
        }
    }

    if (triggers_.empty()) { std::cerr << "ERROR: No numeric triggers found.\n"; return false; }

    long long seqMin = samples_.empty() ? 0 : samples_.front().sequence_number;
    long long seqMax = samples_.empty() ? 0 : samples_.back().sequence_number;

    // Filter triggers to tracking range
    std::vector<long long> inRange;
    for (long long t : triggers_)
        if (t >= seqMin && t <= seqMax) inRange.push_back(t);

    std::cout << "   Total triggers: " << triggers_.size() << "\n";
    std::cout << "   In range [" << seqMin << " … " << seqMax << "]: " << inRange.size() << "\n";
    if (triggers_.size() != inRange.size())
        std::cout << "   Dropped " << (triggers_.size() - inRange.size()) << " out-of-range trigger(s).\n";

    triggers_ = inRange;
    return true;
}

// ─── Step 3: Median filter ────────────────────────────────────────────────────

void MotionExtractor::applyMedianFilter(int window)
{
    std::cout << "[3] Applying median filter (window=" << window << ") …\n";
    filtered_ = samples_;  // copy structure

    int n = (int)samples_.size();
    if (window < 3 || n < window) {
        std::cout << "   Window too small or fewer samples than window — skipping filter.\n";
        return;
    }
    if (window % 2 == 0) ++window;  // force odd

    int half = window / 2;

    for (int elem = 0; elem < 16; ++elem) {
        std::vector<double> col(n);
        for (int i = 0; i < n; ++i) col[i] = samples_[i].T[elem/4][elem%4];

        for (int i = 0; i < n; ++i) {
            int lo = std::max(0, i - half);
            int hi = std::min(n - 1, i + half);
            std::vector<double> window_vals(col.begin() + lo, col.begin() + hi + 1);
            std::nth_element(window_vals.begin(),
                             window_vals.begin() + window_vals.size() / 2,
                             window_vals.end());
            filtered_[i].T[elem/4][elem%4] = (float)window_vals[window_vals.size() / 2];
        }
    }
    std::cout << "   Done.\n";

    // ── Report samples where median filter significantly changed the rotation ──
    int bigChanges = 0;
    for (int i = 0; i < n; ++i) {
        float d = rotDot(samples_[i].T, filtered_[i].T);
        // rotDot range: -3 (opposite) to +3 (identical)
        // <2 means the filter meaningfully changed the rotation (~>15° shift)
        if (d < 2.f) {
            ++bigChanges;
            float angleBefore = rotAngleDeg(samples_[i].T);
            float angleAfter  = rotAngleDeg(filtered_[i].T);
            std::cout << "   [WARN] Median filter large change at sample " << i
                      << " (seq=" << samples_[i].sequence_number << ")"
                      << "  rotDot=" << d
                      << "  angleBefore=" << angleBefore << "°"
                      << "  angleAfter="  << angleAfter  << "°\n";
        }
    }
    if (bigChanges == 0)
        std::cout << "   Median filter made no large rotation changes.\n";
    else
        std::cout << "   Total samples with large filter-induced rotation change: " << bigChanges << "\n";
}

// ─── Step 4: Extract per-volume transforms ────────────────────────────────────

void MotionExtractor::extractTransforms(double ta_s, double timing_offset)
{
    std::cout << "[4] Extracting per-volume transforms";
    if (ta_s > 0.0)
        std::cout << " (TA=" << ta_s << "s, timing_offset=" << timing_offset
                  << " → +" << (timing_offset * ta_s * 1000.0) << " ms into acquisition)";
    std::cout << " …\n";
    transforms_.clear();
    if (filtered_.empty()) filtered_ = samples_;  // no filter applied

    const long long ta_us = static_cast<long long>(ta_s * 1e6);

    // Build sorted index: sequence_number → filtered sample index
    int n = (int)filtered_.size();
    std::vector<long long> seqArr(n);
    for (int i = 0; i < n; ++i) seqArr[i] = filtered_[i].sequence_number;

    Mat4 T0{};
    Mat4 T0_inv{};
    bool hasRef = false;

    for (int vi = 0; vi < (int)triggers_.size(); ++vi) {
        long long tseq = triggers_[vi];

        // Step 1: find the sample nearest by sequence number to get the trigger timestamp
        long long bestDiff = std::abs(seqArr[0] - tseq);
        int triggerIdx = 0;
        for (int i = 1; i < n; ++i) {
            long long diff = std::abs(seqArr[i] - tseq);
            if (diff < bestDiff) { bestDiff = diff; triggerIdx = i; }
        }
        long long trigger_ts_us = filtered_[triggerIdx].timestamp_us;

        // Step 2: compute target timestamp using TA and timing_offset
        //   timing_offset = 0.0 → start of acquisition (= trigger time)
        //   timing_offset = 0.5 → middle of acquisition
        //   timing_offset = 1.0 → end of acquisition
        long long target_ts_us = trigger_ts_us + static_cast<long long>(timing_offset * ta_us);

        // Step 3: find the sample nearest to the target timestamp.
        // If ta_s == 0 (legacy mode) we keep the sequence-number match from step 1.
        int bestIdx = triggerIdx;
        if (ta_s > 0.0) {
            long long bestTsDiff = std::abs(filtered_[0].timestamp_us - target_ts_us);
            bestIdx = 0;
            for (int i = 1; i < n; ++i) {
                long long diff = std::abs(filtered_[i].timestamp_us - target_ts_us);
                if (diff < bestTsDiff) { bestTsDiff = diff; bestIdx = i; }
            }
        }

        const TrackingSample& s = filtered_[bestIdx];
        
        // current_pose transforms from T1 Space to Camera Space (T1_to_cam)
        Mat4 current_pose = s.T;
        fixRotation(current_pose); // Re-orthogonalise the rotation component

        // Establish the baseline reference position at the first fMRI volume trigger
        if (!hasRef) {
            T0 = current_pose;
            T0_inv = current_pose.inverted();
            hasRef = true;
            std::cout << "   Reference pose set from volume 1 (trigger_seq=" << tseq
                      << ", nearest_seq=" << s.sequence_number
                      << ", target_ts=" << target_ts_us << " us"
                      << ", actual_ts=" << s.timestamp_us << " us"
                      << ", lag=" << (s.timestamp_us - target_ts_us) << " us)\n";
        }

        // 1. Calculate raw relative motion in the baseline CSV space
        // (This mathematically equals T0_inv * current_pose)
        Mat4 relative_motion = T0_inv * current_pose;

        Mat4 mat = relative_motion;

        // ── Sanity check: print first 3 full matrices ──────────────────────
        if (vi < 3) {
            std::cout << "   [DEBUG] Volume " << vi+1 << " transform (trigger_seq=" << tseq << "):\n";
            for (int r = 0; r < 4; ++r) {
                std::cout << "     [";
                for (int c = 0; c < 4; ++c)
                    std::cout << std::setw(12) << std::fixed << std::setprecision(6) << mat[r][c]
                              << (c<3 ? ", " : "");
                std::cout << " ]\n";
            }
        }

        VolumeTransform vt;
        vt.volume        = vi + 1;
        vt.trigger_seq   = tseq;
        vt.nearest_seq   = s.sequence_number;
        vt.nearest_ts_us = s.timestamp_us;
        vt.target_ts_us  = target_ts_us;
        vt.time_s        = s.timestamp_us / 1e6;
        vt.T             = mat;
        transforms_.push_back(vt);

        // Flag volumes with suspiciously large rotation
        float angle = rotAngleDeg(mat);
        if (angle > 5.f) {
            std::cout << "   [WARN] Volume " << vi+1
                      << " rotation=" << std::fixed << std::setprecision(2) << angle << "°"
                      << "  t=(" << mat[0][3] << ", " << mat[1][3] << ", " << mat[2][3] << ") mm"
                      << "  nearest_seq=" << s.sequence_number << "\n";
        }
    }

    std::cout << "   Extracted " << transforms_.size() << " transforms.\n";

    // Print translation statistics
    std::vector<double> tx, ty, tz;
    for (const auto& vt : transforms_) {
        tx.push_back(vt.T[0][3]);
        ty.push_back(vt.T[1][3]);
        tz.push_back(vt.T[2][3]);
    }
    auto stats = [](const std::vector<double>& v, const std::string& lbl) {
        double mn = *std::min_element(v.begin(), v.end());
        double mx = *std::max_element(v.begin(), v.end());
        double sum = 0; for (double x : v) sum += x;
        double mean = sum / v.size();
        std::cout << "   " << lbl << ": mean=" << mean
                  << "  range=[" << mn << ", " << mx << "] mm\n";
    };
    stats(tx, "x (m03)");
    stats(ty, "y (m13)");
    stats(tz, "z (m23)");
}

// ─── Step 5: Save to CSV ──────────────────────────────────────────────────────

bool MotionExtractor::saveTransforms(const std::string& path) const
{
    std::ofstream f(path);
    if (!f) { std::cerr << "ERROR: Cannot write: " << path << "\n"; return false; }

    // Header
    f << "volume,trigger_seq,nearest_seq,nearest_ts_us,target_ts_us,time_s";
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            f << ",m" << r << c;
    f << "\n";

    f << std::fixed;
    f.precision(9);
    for (const auto& vt : transforms_) {
        f << vt.volume << "," << vt.trigger_seq << "," << vt.nearest_seq
          << "," << vt.nearest_ts_us << "," << vt.target_ts_us << "," << vt.time_s;
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
                f << "," << vt.T[r][c];
        f << "\n";
    }

    std::cout << "[5] Saved " << transforms_.size() << " transforms → " << path << "\n";
    return true;
}
