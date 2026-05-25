#include "motion_correction.h"

#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

// ─── Step 1: Load 4D fMRI ────────────────────────────────────────────────────

bool MotionCorrector::loadImage(const std::string& path)
{
    std::cout << "[MC 1/4] Loading fMRI: " << path << "\n";

    fmri_.setFilePath(path);
    fmri_.readHeader();

    if (!fmri_.headerIsRead) {
        std::cerr << "ERROR: Could not read header from: " << path << "\n";
        return false;
    }
    if (fmri_.numberOfDimensions < 4 || fmri_.imgDims[3] < 1) {
        std::cerr << "ERROR: Image is not 4D: " << path << "\n";
        return false;
    }

    fmri_.read();
    fmri_.setInterpolationMethod(NIBR::LINEAR);
    imageLoaded_ = true;
    numVols_     = (int)fmri_.imgDims[3];

    std::cout << "   Dimensions: "
              << fmri_.imgDims[0] << " x " << fmri_.imgDims[1]
              << " x " << fmri_.imgDims[2] << " x " << numVols_ << "\n";
    return true;
}

// ─── Step 2: Load transforms CSV ─────────────────────────────────────────────

bool MotionCorrector::loadTransforms(const std::string& csvPath)
{
    std::cout << "[MC 2/4] Loading transforms: " << csvPath << "\n";
    transforms_.clear();

    std::ifstream f(csvPath);
    if (!f) { std::cerr << "ERROR: Cannot open: " << csvPath << "\n"; return false; }

    std::string line;
    std::getline(f, line);  // skip header

    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string tok;
        std::vector<std::string> fields;
        while (std::getline(ss, tok, ',')) fields.push_back(tok);

        // Columns: volume, trigger_seq, nearest_seq, nearest_ts_us, target_ts_us, time_s, m00..m33
        if (fields.size() < 22) {
            std::cerr << "ERROR: Unexpected row width (" << fields.size() << "): " << line << "\n";
            return false;
        }

        CorrectionTransform ct;
        ct.volume = std::stoi(fields[0]);
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
                ct.m[r][c] = std::stof(fields[6 + r * 4 + c]);
        transforms_.push_back(ct);
    }

    transformsLoaded_ = true;
    std::cout << "   Loaded " << transforms_.size() << " transforms.\n";

    if (imageLoaded_ && (int)transforms_.size() != numVols_) {
        std::cerr << "WARNING: transform count (" << transforms_.size()
                  << ") != volume count (" << numVols_ << ").\n";
    }
    return true;
}

// ─── Step 2b: Load SPM realignment parameters ────────────────────────────────

bool MotionCorrector::loadSPMRealignParams(const std::string& rpPath)
{
    std::cout << "[MC 2/4] Loading SPM realignment parameters: " << rpPath << "\n";
    transforms_.clear();

    std::ifstream f(rpPath);
    if (!f) { std::cerr << "ERROR: Cannot open: " << rpPath << "\n"; return false; }

    std::string line;
    int vol = 1;
    while (std::getline(f, line)) {
        // Skip blank lines
        size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;

        std::istringstream ss(line);
        double tx, ty, tz, rx, ry, rz;
        if (!(ss >> tx >> ty >> tz >> rx >> ry >> rz)) continue;

        // Build M = T * Rx * Ry * Rz  (standard column-vector convention).
        //
        // SPM rp.txt stores the motion parameters:
        //   rx = pitch (rotation about X), ry = roll (about Y), rz = yaw (about Z)
        //   tx, ty, tz = translation in mm (NIfTI world space)
        //
        // This matches spm_matrix([tx ty tz rx ry rz]) with default order=0.
        //
        //   Rx = [1,     0,      0   ]
        //        [0,  cos(rx), -sin(rx)]
        //        [0,  sin(rx),  cos(rx)]
        //
        //   Ry = [ cos(ry), 0, sin(ry)]
        //        [   0,     1,    0   ]
        //        [-sin(ry), 0, cos(ry)]
        //
        //   Rz = [cos(rz), -sin(rz), 0]
        //        [sin(rz),  cos(rz), 0]
        //        [   0,        0,    1]
        //
        //   R = Rx * Ry * Rz  (worked out analytically):
        const double cx = std::cos(rx), sx = std::sin(rx);
        const double cy = std::cos(ry), sy = std::sin(ry);
        const double cz = std::cos(rz), sz = std::sin(rz);

        // Row 0
        const double r00 =  cy*cz;
        const double r01 = -cy*sz;
        const double r02 =  sy;
        // Row 1
        const double r10 =  cx*sz + sx*sy*cz;
        const double r11 =  cx*cz - sx*sy*sz;
        const double r12 = -sx*cy;
        // Row 2
        const double r20 =  sx*sz - cx*sy*cz;
        const double r21 =  sx*cz + cx*sy*sz;
        const double r22 =  cx*cy;

        CorrectionTransform ct;
        ct.volume = vol++;

        // Fill row-major Mat4: [R | t]
        ct.m[0][0]=(float)r00; ct.m[0][1]=(float)r01; ct.m[0][2]=(float)r02; ct.m[0][3]=(float)tx;
        ct.m[1][0]=(float)r10; ct.m[1][1]=(float)r11; ct.m[1][2]=(float)r12; ct.m[1][3]=(float)ty;
        ct.m[2][0]=(float)r20; ct.m[2][1]=(float)r21; ct.m[2][2]=(float)r22; ct.m[2][3]=(float)tz;
        ct.m[3][0]=0.f;        ct.m[3][1]=0.f;        ct.m[3][2]=0.f;        ct.m[3][3]=1.f;

        transforms_.push_back(ct);
    }

    if (transforms_.empty()) {
        std::cerr << "ERROR: No parameter rows parsed from: " << rpPath << "\n";
        return false;
    }

    // Sanity check: volume 1 should be (near) identity.
    const Mat4& m0 = transforms_[0].m;
    float offDiag = std::abs(m0[0][1]) + std::abs(m0[0][2])
                  + std::abs(m0[1][0]) + std::abs(m0[1][2])
                  + std::abs(m0[2][0]) + std::abs(m0[2][1]);
    float trans   = std::abs(m0[0][3]) + std::abs(m0[1][3]) + std::abs(m0[2][3]);
    if (offDiag > 0.01f || trans > 0.01f)
        std::cout << "   [WARN] Volume 1 is not identity — SPM file may not be "
                     "zeroed at the reference volume.\n";

    transformsLoaded_ = true;
    std::cout << "   Loaded " << transforms_.size() << " SPM volumes.\n";

    if (imageLoaded_ && (int)transforms_.size() != numVols_) {
        std::cerr << "WARNING: SPM row count (" << transforms_.size()
                  << ") != image volume count (" << numVols_ << ").\n";
    }
    return true;
}

// ─── Step 3: Apply correction ─────────────────────────────────────────────────

bool MotionCorrector::applyCorrection(int maxCorrectedVols)
{
    std::cout << "[MC 3/4] Applying motion correction …\n";

    if (!imageLoaded_)      { std::cerr << "ERROR: No image loaded.\n";      return false; }
    if (!transformsLoaded_) { std::cerr << "ERROR: No transforms loaded.\n"; return false; }
    if ((int)transforms_.size() != numVols_) {
        std::cerr << "ERROR: transform count (" << transforms_.size()
                  << ") != volume count (" << numVols_ << ").\n";
        return false;
    }

    // Clamp maxCorrectedVols: -1 means correct all volumes
    const int corrLimit = (maxCorrectedVols < 0 || maxCorrectedVols > numVols_)
                          ? numVols_ : maxCorrectedVols;

    if (corrLimit < numVols_)
        std::cout << "   Correcting first " << corrLimit << " / " << numVols_
                  << " volumes; output will be trimmed to " << corrLimit << " volumes.\n";

    const int64_t NX = fmri_.imgDims[0];
    const int64_t NY = fmri_.imgDims[1];
    const int64_t NZ = fmri_.imgDims[2];

    // Allocate 4D output trimmed to corrLimit volumes
    {
        int64_t dims4[7] = { NX, NY, NZ, corrLimit, 1, 1, 1 };
        float   pixDims4[7];
        memcpy(pixDims4, fmri_.pixDims, sizeof(float) * 7);
        result_.create(4, dims4, pixDims4, fmri_.ijk2xyz, true);
        result_.setInterpolationMethod(NIBR::LINEAR);
    }

    for (int vol = 0; vol < corrLimit; ++vol) {

        // ── Build a 3D view of volume `vol` from the 4D input ──────────────
        NIBR::Image<float> volIn;
        {
            int64_t dims3[7] = { NX, NY, NZ, 1, 1, 1, 1 };
            volIn.create(3, dims3, fmri_.pixDims, fmri_.ijk2xyz, true);
            volIn.setInterpolationMethod(NIBR::LINEAR);
            for (int64_t i = 0; i < NX; ++i)
                for (int64_t j = 0; j < NY; ++j)
                    for (int64_t k = 0; k < NZ; ++k)
                        volIn.data[volIn.sub2ind(i, j, k)] =
                            fmri_.data[fmri_.sub2ind(i, j, k, vol)];
        }

        // ── Resample using the corrective transform ─────────────────────────
        NIBR::Image<float> volOut;
        {
            int64_t dims3[7] = { NX, NY, NZ, 1, 1, 1, 1 };
            volOut.create(3, dims3, fmri_.pixDims, fmri_.ijk2xyz, true);
            volOut.setInterpolationMethod(NIBR::LINEAR);
        }

        NIBR::imgResample<float, float[4][4], float>(
            &volOut, &volIn, transforms_[vol].m.data);

        // ── Copy resampled voxels into result ──────────────────────────────
        for (int64_t i = 0; i < NX; ++i)
            for (int64_t j = 0; j < NY; ++j)
                for (int64_t k = 0; k < NZ; ++k)
                    result_.data[result_.sub2ind(i, j, k, vol)] =
                        volOut.data[volOut.sub2ind(i, j, k)];

        if ((vol % 20) == 0 || vol == corrLimit - 1)
            std::cout << "   [corrected] Volume " << std::setw(4) << vol + 1
                      << "/" << corrLimit
                      << "  t=(" << std::fixed << std::setprecision(2)
                      << transforms_[vol].m[0][3] << ", "
                      << transforms_[vol].m[1][3] << ", "
                      << transforms_[vol].m[2][3] << ") mm\n";
    }

    std::cout << "   Done.\n";
    return true;
}

// ─── Step 4: Save result ─────────────────────────────────────────────────────

bool MotionCorrector::saveResult(const std::string& path)
{
    std::cout << "[MC 4/4] Saving result: " << path << "\n";

    if (!result_.headerIsRead || result_.data == nullptr) {
        std::cerr << "ERROR: No result to save. Run applyCorrection() first.\n";
        return false;
    }

    result_.write(path);
    std::cout << "   Saved.\n";
    return true;
}
