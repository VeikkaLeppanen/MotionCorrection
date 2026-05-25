#include <iostream>
#include "nibrary.h"
#include "motion_extraction.h"
#include "motion_correction.h"

int main(int argc, char* argv[])
{
    // Parse optional named arguments first, removing them from the positional list
    double ta_s          = 0.0;   // acquisition time in seconds (0 = legacy mode)
    double timing_offset = 0.0;   // fraction of TA: 0=start, 0.5=middle, 1.0=end
    int    maxCorrectedVols = -1; // -1 = correct all
    std::string spmRpPath;        // non-empty → SPM rp.txt mode

    std::vector<std::string> posArgs;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--ta" && i + 1 < argc) {
            ta_s = std::stod(argv[++i]);
        } else if (a == "--timing" && i + 1 < argc) {
            timing_offset = std::stod(argv[++i]);
        } else if (a == "--spm-rp" && i + 1 < argc) {
            spmRpPath = argv[++i];
        } else {
            posArgs.push_back(a);
        }
    }

    // ── Two modes ─────────────────────────────────────────────────────────────
    //   Normal:   <tracking.csv> <trigger.csv> <fmri.nii.gz> <output.nii.gz>
    //   SPM mode: --spm-rp <rp.txt>            <fmri.nii.gz> <output.nii.gz>

    const bool spmMode = !spmRpPath.empty();

    const size_t requiredArgs = spmMode ? 2 : 4;
    if (posArgs.size() < requiredArgs || posArgs.size() > requiredArgs + 1) {
        if (spmMode) {
            std::cerr << "Usage (SPM mode): " << argv[0]
                      << " --spm-rp <rp.txt> <fmri.nii.gz> <output.nii.gz>"
                      << " [max_corrected_vols]\n";
        } else {
            std::cerr << "Usage: " << argv[0]
                      << " <tracking.csv> <trigger.csv> <fmri.nii.gz> <output.nii.gz>"
                      << " [max_corrected_vols]"
                      << " [--ta <seconds>] [--timing <0.0-1.0>]\n"
                      << "\n"
                      << "  --ta <s>          Acquisition time per volume in seconds.\n"
                      << "  --timing <f>      Fractional position within TA to sample:\n"
                      << "                      0.0 = start of acquisition (default)\n"
                      << "                      0.5 = middle of acquisition\n"
                      << "                      1.0 = end of acquisition\n"
                      << "\n"
                      << "  --spm-rp <rp.txt> Skip tracking extraction and apply SPM\n"
                      << "                    realignment parameters directly.\n";
        }
        return 1;
    }

    std::string tracking, trigger, fmriPath, outputPath;

    if (spmMode) {
        fmriPath   = posArgs[0];
        outputPath = posArgs[1];
        if (posArgs.size() == 3) {
            try { maxCorrectedVols = std::stoi(posArgs[2]); }
            catch (...) {
                std::cerr << "ERROR: max_corrected_vols must be an integer.\n";
                return 1;
            }
        }
    } else {
        tracking   = posArgs[0];
        trigger    = posArgs[1];
        fmriPath   = posArgs[2];
        outputPath = posArgs[3];
        if (posArgs.size() == 5) {
            try { maxCorrectedVols = std::stoi(posArgs[4]); }
            catch (...) {
                std::cerr << "ERROR: max_corrected_vols must be an integer.\n";
                return 1;
            }
        }
        if (timing_offset < 0.0 || timing_offset > 1.0) {
            std::cerr << "ERROR: --timing must be between 0.0 and 1.0.\n";
            return 1;
        }
        if (ta_s == 0.0 && timing_offset != 0.0) {
            std::cerr << "WARNING: --timing has no effect without --ta"
                         " (using sequence-number matching).\n";
        }
    }

    // Derive CSV path by stripping .nii.gz from output and appending _transforms.csv
    std::string csvPath = outputPath;
    if (csvPath.size() > 7 && csvPath.substr(csvPath.size()-7) == ".nii.gz")
        csvPath = csvPath.substr(0, csvPath.size()-7);
    else if (csvPath.size() > 4 && csvPath.substr(csvPath.size()-4) == ".nii")
        csvPath = csvPath.substr(0, csvPath.size()-4);
    csvPath += "_transforms.csv";

    NIBR::INITIALIZE();

    MotionCorrector corrector;
    if (!corrector.loadImage(fmriPath)) return 1;

    if (spmMode) {
        // ── SPM mode: apply rp.txt directly ──────────────────────────────────
        std::cout << "\n=== SPM Realignment Mode ===\n";
        if (!corrector.loadSPMRealignParams(spmRpPath)) return 1;
    } else {
        // ── Normal mode: extract transforms from tracking data ────────────────
        std::cout << "\n=== Phase 1: Motion Extraction ===\n";
        MotionExtractor extractor;
        if (!extractor.loadTracking(tracking))   return 1;
        if (!extractor.loadTriggers(trigger))    return 1;
        extractor.applyMedianFilter(11);
        extractor.extractTransforms(ta_s, timing_offset);
        if (!extractor.saveTransforms(csvPath))  return 1;

        std::cout << "\n=== Phase 2: Motion Correction ===\n";
        if (!corrector.loadTransforms(csvPath))  return 1;
    }

    if (!corrector.applyCorrection(maxCorrectedVols)) return 1;
    if (!corrector.saveResult(outputPath))            return 1;

    std::cout << "\nDone.\n";
    return 0;
}
