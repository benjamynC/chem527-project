# Judgment log: <your name></your>

## How I used AI in this project

I used AI primarily for coding assistance as well as for assistance in selecting, implementing, and testing data processing methods. Going into the project, I had already made decisions on how to do baseline subtraction and that peak fitting would be done, due to the sloped drift typical in LC methods and the high overlap in peaks. The methods of validating these choices, checking for negative valleys for the baseline and comparing gaussian vs EMG for peak fitting, were suggested by the agent. For these, as well as later suggestions on the method of peak alignment, testing to see if there was a time delay, and handling error analysis, I drew on what we learned in class to verify the choices being made such as confirming the choice made sense with my understanding of the method (consulting Wikipedia descriptions), looking at residuals, and avoiding overfitting by looking at how much a choice changed the residuals relative to sd. 

## Entries

### Nov 21: Peak allignment between chromatogram and fraction table

- **What the assistant suggested:** a window around the times of either 0.1 min (the step size) or 0.25 min
- **What I did:** changed to a window of 0.1 min total *beginning* with the reported time.
- **Why, from my data:** Claude's suggestion was treating the fraction table times as if they were peak centers. While they may have only reported the 'peak center' fraction (ie. only reporting the fraction where the most of a protein apepars and not the ones before or after where there would still be some of that protein present), this is much more likely to be the recorded collection start time of that fraction, pooling for the 0.1 minute after. The significant difference in step time (0.1 min) vs the chromatogram (0.005 min) means that this change would likely end up excluding some peaks whose centers would otherwise fall in that window, or including peaks from the previous fraction. I confirmed this by ensuring there was good line up between the fractions treated as 'bins' and the peaks in the chromatogram (see figure at the end of task 005 in the notebook)

### Nov 22: Prominence threshold

- **What the assistant suggested:** a prominance threshold of 1% and a 'check' that confirms this choice with one above and one below (0.5 and 2%).
- **What I did:** changed to a range of 5 values with fine points in the region below 1% (0.8, 0.5, and 0.2%) and one above (2%) and then re-set the threshold parameter to 0.8%
- **Why, from my data:** Claude's suggestion itself stated that the goal with the threshold is for it to lie in a region where real peaks are counted and noise isn't, and that this is expected to be in a gap between the two sets. It asserted 1% was the ideal choice, saying 2% missed to many real peaks, but the 1% to 0.5% change was comporable or smaller than the 1% to 2% change for most species. I input a larger, and finer array of threshold values to asses at it seemed that 1% was on the cusp for inclusion of shoulder peaks, and in the region 1-0.5% less change occured than in the range 2-1% or 0.5-0.2%, indicating that this was the 'gap' between real peaks and noise. Because of this I changed the parameter for threshold to 0.8% and moved this check to the beginning of the workflow so that subsequent analysis would include all real peaks set by the optimized threshold, as apposed to towards the end primarily as a justification for actions already taken.

### Dec 09: baseline block bounds

- **What the assistant suggested:** using the baseline block bounds set for N. nigricollis in the `working-draft.ipynb` for all species
- **What I did:** set the bounds per-species to cover the retention time table listed peaks and any other prominent peaks
- **Why, from my data:** the different species have different peak retention times, so using N. nigricollis's block on that species gives a baseline calculated on only the peak-less region of the chromatogram, but that block on a different species leaves peaks in the anchor data.

### Dec 09: fraction/peak assignments

- **What the assistant suggested:** matching chromatogram peaks to venom components in fractions by the start of the UV feature 
- **What I did:** matched to the fitted peak center. I also added a wider fallback window for unmatched fractions
- **Why, from my data:** N. haje had a listed retention time that wasn't being assigned to a peak, even though the peak overlapped with when that fraction was collected. claiming N haje had no PLA2 peaks didnt agree with the data and was a product of data processing choices, and matching with the peak center agrees better with how the retention time table was constructed which was likely assigning toxins to the fraction they are most abundant in. This changed the mol% PLA2 of N Haje from below detection limit to 2.4%

