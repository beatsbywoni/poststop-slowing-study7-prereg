# Slowing after failed and successful stops: third preregistered test (Study 7; UCLA CNP, OpenNeuro ds000030, participants with a diagnosis)

This repository holds the preregistration and the analysis code of a confirmatory test in the stop-signal task of the UCLA Consortium for Neuropsychiatric Phenomics (OpenNeuro ds000030; Poldrack et al., 2016), for the participants with a diagnosis other than CONTROL, and the public workflows that run them. The data are never placed in this repository; the workflows fetch the files from the public mirror `OpenNeuroDatasets/ds000030` at run time.

Order of events, each visible in the commit history and in the workflow logs (Actions tab):

1. Analysis code, its validation on the control participants (analyzed earlier as Study 5), and the counts workflow are committed.
2. The workflow `counts-without-response-times` fetches the files and commits counts computed without reading the response-time column.
3. The registration, the checksums, and the workflow `registered-analysis` are committed and archived at Zenodo. The workflow is scheduled for a fixed time at least two days later.
4. At the scheduled time the workflow verifies the checksums, fetches the files at the registered commit, runs the code, and commits the results.

Author: Hongwon Jeong (Hanyang University ERICA; ORCID 0009-0003-7908-7478).
