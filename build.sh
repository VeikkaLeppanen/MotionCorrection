#!/bin/bash

# Always work relative to the directory this script lives in
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cd "$SCRIPT_DIR"

# Set NIBRARY_ROOT if not already set
if [ -z "$NIBRARY_ROOT" ]; then
    export NIBRARY_ROOT=$(readlink -f "/home/veikka/Work/nibrary_temp/nibrary")
fi

# Create build directory if it doesn't exist
mkdir -p build

cd build

# Auto-detect nibrary version from the install directory
NIBRARY_VERSION=$(ls "$NIBRARY_ROOT/install/include/" | grep "nibrary_v" | head -1)
if [ -z "$NIBRARY_VERSION" ]; then
    echo "Error: Could not find nibrary version in $NIBRARY_ROOT/install/include/"
    exit 1
fi
echo "Detected nibrary version: $NIBRARY_VERSION"

export NIBRARY_VERSION=$NIBRARY_VERSION

# Run CMake and build
cmake -DCMAKE_BUILD_TYPE=Release -DNIBRARY_VERSION=$NIBRARY_VERSION ..
make

DATE="13.5.2026"
RUN="run1"

TRACKING=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/tracking_log.csv
TRIGGER=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/Trigger_A_in_20260513_134320.csv
# FMRI=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/fMRI_4D_coreg_to_T1.nii.gz
FMRI=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/fMRI_raw.nii.gz
FMRI_T1=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/fMRI_T1_transform.txt
OUTPUT=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/motion_corrected.nii.gz
REG_CORRECTION=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/SUBJECT_registration_reg_correction.txt

FMRI_RAW=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/fMRI_raw.nii.gz
RP=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/rp.txt
SPM_OUTPUT=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/motion_corrected_spm.nii.gz

# FMRI=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/T1_series.nii.gz
# OUTPUT=/home/veikka/Work/EEG/DataStream/NDICamera/PositionDataAnalysis/${DATE}/${RUN}/motion_corrected_T1.nii.gz

# Timing parameters for motion extraction
# TA: acquisition time per volume in seconds (set to 0 to use legacy sequence-number matching)
# TIMING_OFFSET: fractional position within TA to sample (0.0=start, 0.5=middle, 1.0=end)
TA=0.95
TIMING_OFFSET=0.5

# Only resample the first N volumes; the rest are copied directly.
# Set to -1 (or remove the argument) to correct all volumes.
# MAX_CORRECTED_VOLS=40

if [ $? -eq 0 ]; then
    echo ""
    echo "Build complete!"
    echo "--- Running extraction + correction ---"
    ./motion_correction $TRACKING $TRIGGER $FMRI $OUTPUT $MAX_CORRECTED_VOLS --ta $TA --timing $TIMING_OFFSET --fmri-t1 $FMRI_T1 --reg-correction $REG_CORRECTION

    # ── SPM comparison mode ────────────────────────────────────────────────
    # Uncomment to apply SPM realignment parameters instead of NDI tracking:
    #
    # ./motion_correction --spm-rp $RP $FMRI_RAW $SPM_OUTPUT
else
    echo "Build failed!"
    exit 1
fi
