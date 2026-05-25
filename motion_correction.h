#pragma once

#include "nibrary.h"
#include "aux_math.h"

#include <string>
#include <vector>

// ─── Per-volume transform (loaded from mc_transforms CSV) ────────────────────
struct CorrectionTransform {
    int volume;   // 1-based
    Mat4 m;       // row-major corrective transform
};

// ─── MotionCorrector ─────────────────────────────────────────────────────────
// Simple 4-step class:
//   1. loadImage()       – load 4D fMRI NIfTI
//   2. loadTransforms()  – read mc_transforms CSV produced by MotionExtractor
//   3. applyCorrection() – resample each volume into reference space
//   4. saveResult()      – write corrected 4D NIfTI
//
// Each step prints progress so you can trace exactly what is happening.

class MotionCorrector {
public:
    // Step 1 – load 4D fMRI
    bool loadImage(const std::string& path);

    // Step 2a – load CSV produced by MotionExtractor::saveTransforms()
    bool loadTransforms(const std::string& csvPath);

    // Step 2b – load an SPM realignment parameter file (rp_*.txt).
    //
    // SPM rp.txt format: one row per volume, 6 whitespace-separated values:
    //   tx ty tz rx ry rz
    // where tx/ty/tz are translations in mm and rx/ry/rz are rotations in
    // radians (pitch/roll/yaw about X, Y, Z respectively).
    //
    // The rigid-body matrix is built as  M = T * Rx * Ry * Rz  using the
    // standard column-vector convention, matching nibrary's world-space
    // coordinate system.  Volume 1 in the file is expected to be all zeros
    // (identity), exactly as SPM writes it.
    bool loadSPMRealignParams(const std::string& rpPath);

    // Step 3 – apply motion correction via imgResample.
    // maxCorrectedVols: only the first N volumes are resampled; the rest are
    // copied directly from the input. Pass -1 (default) to correct all volumes.
    bool applyCorrection(int maxCorrectedVols = -1);

    // Step 4 – save corrected 4D image
    bool saveResult(const std::string& path);

    // Accessors for inspection
    const std::vector<CorrectionTransform>& transforms() const { return transforms_; }
    int numVolumes() const { return numVols_; }

private:
    NIBR::Image<float> fmri_;
    NIBR::Image<float> result_;
    std::vector<CorrectionTransform> transforms_;
    bool imageLoaded_     = false;
    bool transformsLoaded_= false;
    int  numVols_         = 0;
};
