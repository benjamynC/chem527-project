# Judgment log: <your name></your>

## How I used AI in this project

(Final submission only.)

## Entries

### Nov 21: Peak allignment between chromatogram and fraction table

- **What the assistant suggested:** a window around the times of either 0.1 min (the step size) or 0.25 min
- **What I did:** changed to a window of 0.1 min total *beginning* with the reported time.
- **Why, from my data:** Claude's suggestion was treating the fraction table times as if they were peak centers. While they may have only reported the 'peak center' fraction (ie. only reporting the fraction where the most of a protein apepars and not the ones before or after where there would still be some of that protein present), this is much more likely to be the recorded collection start time of that fraction, pooling for the 0.1 minute after. The significant difference in step time (0.1 min) vs the chromatogram (0.005 min) means that this change would likely end up excluding some peaks whose centers would otherwise fall in that window, or including peaks from the previous fraction. I confirmed this by ensuring there was good line up between the fractions treated as 'bins' and the peaks in the chromatogram (see figure at the end of task 005 in the notebook)

### Nov 22: Prominence threshold

- **What the assistant suggested:** a prominance threshold of 1% and a 'check' that confirms this choice with one above and one below (0.5 and 2%).
- **What I did:** changed to a range of 5 values with fine points in the region below 1% (0.8, 0.5, and 0.2%) and one above (2%) and then re-set the threshold parameter to 0.8%
- **Why, from my data:** Claude's suggestion itself stated that the goal with the threshold is for it to lie in a region where real peaks are counted and noise isn't, and that this is expected to be in a gap between the two sets. It asserted 1% was the ideal choice, saying 2% missed to many real peaks, but the 1% to 0.5% change was comporable or smaller than the 1% to 2% change for most species. I input a larger, and finer array of threshold values to asses at it seemed that 1% was on the cusp for inclusion of shoulder peaks, and in the region 1-0.5% less change occured than in the range 2-1% or 0.5-0.2%, indicating that this was the 'gap' between real peaks and noise. Because of this I changed the parameter for threshold to 0.8% and moved this check to the beginning of the workflow so that subsequent analysis would include all real peaks set by the optimized threshold, as apposed to towards the end primarily as a justification for actions already taken.
