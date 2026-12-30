# Fiber tractography with different trackers

The script [Example5_MultipleTrackers.m](Example5_MultipleTrackers.m) compares, in a region of interest:

- the default deterministic tracker;
- the experimental semi-deterministic tracker (`DistProbSHTracker`), which can sample any of the FOD peaks and randomly perturbs the step size and angle threshold.

The tracker is selected with the global setting `MRIToolkit.fibertracker.type` before calling `MRTTrack.PerformFODBased_FiberTracking`. The script uses the GRL output of [Example 2](../3_SphericalDeconv) and a seeding mask (`SEED_CT.nii`) that you can draw on your region of interest.
