#pragma once

#include "aux_math.h"

#include <string>
#include <vector>

// ─── Data structures ──────────────────────────────────────────────────────────

struct TrackingSample {
    long long timestamp_us;
    long long sequence_number;
    Mat4 T;   // absolute pose as 4×4 rigid-body matrix
};

struct VolumeTransform {
    int       volume;          // 1-based
    long long trigger_seq;     // sequence number from trigger file
    long long nearest_seq;     // nearest tracking sequence used
    long long nearest_ts_us;   // timestamp of that sample
    long long target_ts_us;    // target timestamp (trigger_ts + timing_offset * TA)
    double    time_s;
    Mat4      T;               // final per-volume transform (identity = no motion)
};

// ─── MotionExtractor class ────────────────────────────────────────────────────

// Controls the initial sign of the reconstructed quat_z for the FIRST sample.
// All subsequent samples use auto-continuity (sign chosen to match the previous sample).
//  +1  = first sample uses positive quat_z (raw CSV value)
//  -1  = first sample uses negative quat_z
//   0  = same as +1 (keep positive)
static constexpr int QUAT_Z_SIGN = -1;

class MotionExtractor {
public:
    bool loadTracking(const std::string& path);
    bool loadTriggers(const std::string& path);
    void applyMedianFilter(int window = 11);

    // Extract per-volume transforms.
    //   ta_s          : acquisition time in seconds (time the scanner acquires
    //                   data within one TR).  Set to 0 to use sequence-number
    //                   matching (legacy behaviour).
    //   timing_offset : fractional position within TA at which to sample the
    //                   tracker pose.
    //                     0.0 = start of acquisition  (default / legacy)
    //                     0.5 = middle of acquisition
    //                     1.0 = end   of acquisition
    void extractTransforms(double ta_s = 0.0, double timing_offset = 0.0);
    bool saveTransforms(const std::string& path) const;

    // Load an fMRI-to-T1 rigid transform from an MRtrix .txt file
    // (space-separated 4×4 matrix, comment lines starting with '#' are ignored).
    // When loaded, extractTransforms() will express relative motion in fMRI space
    // by applying the change-of-basis:  rel_fMRI = F_inv * rel_T1 * F
    bool loadFmriT1Transform(const std::string& path);

    // Set a 4×4 registration correction matrix to be pre-multiplied onto every
    // volume transform (including the reference) during extractTransforms().
    // This is a global coordinate-frame correction: applying it to all volumes
    // preserves their relative motion while moving all of them into the corrected
    // space.  T_correction = T_correct * T_incorrect^-1
    void setRegistrationCorrection(const Mat4& m) { regCorrection_ = m; hasRegCorrection_ = true; }
    void clearRegistrationCorrection()             { hasRegCorrection_ = false; }

    bool       hasMeshToTool()    const { return hasMeshToTool_; }
    const Mat4& meshToTool()      const { return meshToTool_; }

    bool        hasFmriT1()       const { return hasFmriT1_; }
    const Mat4& fmriT1Transform() const { return fmriT1_; }

    const std::vector<TrackingSample>&  samples()    const { return samples_; }
    const std::vector<long long>&       triggers()   const { return triggers_; }
    const std::vector<VolumeTransform>& transforms() const { return transforms_; }

private:
    std::vector<TrackingSample>  samples_;
    std::vector<TrackingSample>  filtered_;
    std::vector<long long>       triggers_;
    std::vector<VolumeTransform> transforms_;

    Mat4 meshToTool_;
    bool hasMeshToTool_ = false;

    Mat4 fmriT1_;           // fMRI-to-T1 rigid transform (from MRtrix .txt)
    bool hasFmriT1_ = false;

    Mat4 regCorrection_;    // registration correction matrix (pre-multiplied onto non-reference volumes)
    bool hasRegCorrection_ = false;

    // Re-orthogonalise rotation block via Gram-Schmidt (removes median-filter drift)
    static void fixRotation(Mat4& m);
};
