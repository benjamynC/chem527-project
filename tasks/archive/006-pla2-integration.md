# 006: PLA2 peak integration

- **Status:** done
- **Created:** 2026-11-12
- **Updated:** 2026-11-22
- **Due:** 2026-11-22, after task 005 and before task 007

## Goal

Using the example species chosen in task 005, one of the three PLA2 peaks overlaps with a 3FTx peak assigned the same fraction time and there is no return to baseline between peaks. Thus, peak fitting is done using either gaussian or EMG fitting, using gaussian unless EMG lowers the rms residuals of peaks by more than one standard deviation of the noise (found in 005). Integrate the total area under the curve for all PLA2 peaks and all non-PLA2 peaks, at 220 and 254 nm, from the baseline-corrected and aligned chromatograms of task 005.

## Progress log

11/22 Added to working-draft.ipynb. Peak fitting was chosen to be EMG because the rms reduction condition was met.  in initial peak fitting, five peaks were matched to fractions in the fraction table and four were unlisted. four fractions did not have a matched peak in the chromatogram, and were tested individually to determine if adding them caused sufficient improvement, but none did using the EMG fit. One did using the gaussian fit (17.4 min), but this did not improve the fit in a maner that changed the previous EMG decision. Regardless, all three PLA2 peaks are well fit, though the one overlapping completely with the 3FTx fraction time cannot be seperated and is thus was checked as counted for both PLA2 area and non-PLA2 area.

## Outcome

Integration was done using the chosen and checked parameters (EMG, baseline order 4, fit window 15.0-19.0 min, total area 14-21 min) resulting in PLA2 % = 43.1 (220 nm) and 45.2 (254 nm) with the 17.2 mixed shoulder counted as PLA2, and 41.8 and 44.4 with it counted as non-PLA2. The fits are checked, with a final A220 residual rms 6,962 (12.8x noise sd, 4.4x anchor rms), the components sum to 1.003 (220 nm) and 1.014 (254 nm) of the trapezoid area in the fit window (want within ~1% so 220 passes and 254 is very close). The 18.745 component ends at its tau upper bound (0.3 min) but is unidentified and not part of the PLA2 area. Sensitivity of PLA2 % for Gaussian shape is +3.0/-1.2 at 220 nm and +2.8/-1.2 at 254 nm (and keeps the 17.4 candidate), for baseline order 3 -0.9/-1.0 and -0.7/-0.7, and for 254 nm fitted freely 0.0 at 220 nm and -1.1/-1.9 at 254 nm, showing large changes for the fit type and small changes for other choices made.
