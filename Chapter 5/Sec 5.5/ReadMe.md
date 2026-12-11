Programs in this folder are for comparing the JT and CPZ designs:

1. Run Run_CPZ_JT_Design.r to get the CPZ results first.
2. It then sources Run_JT.r to get the JT results that match on ESS for each delta in deltavec.
3. Finally, it sources GeneratePlots.r to create the plots.

Note to Ani:

1. Can we  source Run_JT.R inside CPZ_Run.r so that the use doesn't have to run it. And also source GeneratePlots.R so user only has to run CPZ_Run.R and get all the tables and graphs? Call the combined program Run_CPZ_JT_Design.r. - DONE
2. Ensure that all subfolders are created if they do not already exist. - DONE
