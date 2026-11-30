# Preregistration: Slowing after failed and successful stops, third confirmatory test (Study 7; UCLA CNP, OpenNeuro ds000030, participants with a diagnosis)

Author: Hongwon Jeong (Center for Creative Convergence Education, Hanyang University ERICA; beatsbywoni@hanyang.ac.kr; ORCID 0009-0003-7908-7478)
Written: 30 November 2026, 23:53 UTC. Type: analysis plan registered before the analysis of existing, public data (secondary data).

## 1. Background and what is already known

The project asks whether go responses at the trial after a stop signal (n + 1) are slowed more after failed than after successful stops. Stops fail when responding is fast, so the trial before the stop trial (n − 1) serves as baseline (double difference of Bissett & Logan, 2011). Known when this registration was written:

- Exploratory analyses of three samples: failed minus successful 19 ms pooled.
- Study 5 (preregistered; https://doi.org/10.5281/zenodo.24685492): 25.9 ms [14.4, 37.3] pooled over two samples. One of them consisted of the control participants of the data set used here: 24.1 ms [11.3, 37.3], d_z 0.33; 35 ms in the session before the scan and 11 ms [−7, 27] in the scanner (exploratory).
- Study 6 (preregistered, run by public workflows; https://doi.org/10.5281/zenodo.24686838): 111.6 ms [83.5, 139.5] in a task in which participants waited for the stop signal and go RT rose over the run. Two of its registered tests proved uninformative under that trend, and one premise was not supported.
- Exploratory analyses after Study 6 (Addendum K of the analysis plan): a residual of RT(n + 1) after failed stops, given the RT of the failed stop, is biased upward by about 4 ms under a staircase unless the stop-signal delay is a predictor; with the delay it recovered simulated slowing within 1 ms. In the control participants of the present data set this delay-controlled residual was 57 ms.

Automated reviews of the manuscript (a language model in the roles of an editor and of reviewers) objected that Study 5 was registered and run on the same day on files that had been downloaded, that Study 6 used a task that is not a standard stop-signal task, and that both were run on the day of the exploratory analyses. This study therefore uses a standard task, public workflows, and a fixed waiting period: the registered analysis is scheduled in the workflow file for 3 December 2026, 03:00 UTC, about two days after this registration.

## 2. Data

UCLA Consortium for Neuropsychiatric Phenomics (Poldrack et al., 2016, Scientific Data, 3, 160110), OpenNeuro ds000030, tasks `stopsignal` (in the MRI scanner) and `stopsignaltraining` (session before the scan): all participants whose diagnosis in `participants.tsv` is not CONTROL (schizophrenia, bipolar disorder, attention-deficit/hyperactivity disorder). Each session has 128 trials with 25% stop trials, arrows as go stimuli, a tone as stop signal, and stop-signal delays set by staircases. Files are fetched from the public mirror `OpenNeuroDatasets/ds000030` at commit 4070b6eea231517bfeff42527a46d9d166ac4e13. No data are collected.

The sample is clinical. The earlier samples were students, online workers, and community controls, so this study tests whether the difference generalizes to adults with psychiatric diagnoses; reduced slowing after failed stops has been reported for attention-deficit/hyperactivity disorder in children (Schachar et al., 2004). The data set was chosen because its task is standard, its format is the one for which the code could be validated on participants analyzed before, and none of its files had been obtained. I know of no other public data set with a standard stop-signal task, trial-level files in a public git mirror, and more than about 100 participants that I have not analyzed.

## 3. What has been seen of these data before this registration

- For Study 5, only the files of the 130 control participants were downloaded and analyzed. The files of the participants with a diagnosis have not been downloaded to any environment that I use, and none of their response times has been displayed, summarized, or analyzed.
- The public workflows `counts-without-response-times` and `counts-without-response-times-both-sessions` of this repository (30 November 2026, 23:49 and 23:51 UTC; logs in the Actions tab; results committed by the workflows). The first fetched only the scanner session, because the files of the session before the scan lie in another folder; the second fetched both. Both computed counts with the column `ReactionTime` excluded when the files were read.
- Counts (no response time): 140 participants (50 schizophrenia, 49 bipolar disorder, 41 attention-deficit/hyperactivity disorder), each with two sessions; medians per participant of 256 trials, 31 failed and 33 successful stops (probability of responding .48), and 11 failed and 11 successful stops with correct go trials before and after. All 140 are eligible by the rules below.
- The code was validated by running it with the option `--group=CONTROL` on the control participants, where it reproduces the registered values of Study 5 exactly (`validation_controls.json`).
- I cannot prove from outside that I did not obtain the files in another way. What can be checked is the commit history of this repository, the workflow logs, and that the registered analysis is run by the workflow at the scheduled time.

## 4. Scores

Trials are the rows with `trial_type` GO or STOP of an events file, in order; the two sessions are two runs. A scored go trial is a GO row with outcome SuccessfulGo and a correct response, with a response time from 0.15 to 3 s. Failed and successful stops are STOP rows with outcome UnsuccessfulStop and SuccessfulStop.

**Double difference.** An event is a trial n (failed stop, successful stop, or scored go trial) whose trials n − 1 and n + 1 in the same run are scored go trials. Per participant and kind, the change is the mean of RT(n + 1) − RT(n − 1) over both runs. Slowing after a kind of stop trial is its change minus the change around go trials; the quantity of interest is failed minus successful. Participants need at least two events of each of the three kinds.

**Delay-controlled residual after failed stops.** Pairs (n, n + 1) with n + 1 a scored go trial and n either a scored go trial or a failed stop with a response time from 0.15 to 3 s. The delay in force is the stop-signal delay of a stop trial and, for a go trial, that of the next stop trial in the run. Per participant with at least 10 go pairs and 4 failed pairs: the least-squares regression of RT(n + 1) on RT(n) and the delay in force among go pairs, with run means removed; for each failed pair, observed RT(n + 1) minus the predicted value; the participant's value is the mean. It estimates slowing after failed stops relative to go trials without the trial n − 1.

**Carry-over slope.** Per run, the least-squares line of correct go RT on trial position is subtracted from all RTs. RT(n) and RT(n + 1) of the pairs are centered within participant, run, and kind of trial n; the slope of RT(n + 1) on RT(n) is pooled over participants (sum of cross-products divided by sum of squares), for go pairs and for failed pairs.

Intervals: 95% percentile bootstrap, 10,000 resamples of participants (seed 20261290).

## 5. Hypotheses and decision rules

- **H22 (primary).** Double difference, failed minus successful > 0. Supported if the lower limit of the 95% interval is above 0; contradicted if the upper limit is below 0; otherwise inconclusive.
- **H23.** Delay-controlled residual after failed stops > 0. Supported if the lower 95% limit is above 0; contradicted if the upper limit is below 0.
- **H24 (premise).** RT(n − 1), failed minus successful < 0. Supported if the upper 95% limit is below 0.
- **H25 (no full reset).** The carry-over slope across failed stops is above 0. Supported if its lower 95% limit is above 0; a full reset is indicated if its upper limit is below a quarter of the slope estimate of go trials. This test can exclude a full reset of speed after failed stops; it cannot exclude a partial one.

Numbering continues from the earlier registrations (H1 to H21). If H22 is not supported, this will be reported as a failure to confirm the difference in adults with these diagnoses, whatever the earlier samples showed.

## 6. Registered descriptive analyses (no tests)

Slowing after failed and after successful stops; the contrast without a baseline; all of these and the residual with the linear trend removed per run; failed minus successful with medians of the trial changes; by session (scanner, session before the scan); by diagnosis; on events in which the arrow repeated or changed from n to n + 1; without failed stops whose response time was shorter than the stop-signal delay; the slope across go trials and the difference of the slopes; d_z and the share of participants with a positive value. Any further analysis will be labeled exploratory.

## 7. Power

With 140 participants and a two-sided test at .05 of the mean participant value against zero (`power_study7.json`): power .22, .42, .65, .84, .94, .97, .997 for d_z of 0.10, 0.15, 0.20, 0.25, 0.30, 0.33, 0.40; d_z of 0.17, 0.24, and 0.31 gives power .50, .80, and .95. In the control participants of the same task d_z was 0.33.

## 8. Code and execution

`study7_confirmatory.py` computes every registered quantity and the decisions. The workflow `registered-analysis` (`.github/workflows/run.yml`) is scheduled for 3 December 2026, 03:00 UTC. It verifies the checksums of the registration, the code, and the other registered files against `SHA256SUMS`, fetches the files at the commit above, runs the code, and commits `results_study7.json` and `run_log.txt`; it refuses to run a second time. GitHub may start scheduled workflows late. If the scheduled run has not started by 3 December 2026, 09:00 UTC, the same workflow will be started by hand and this will be reported. If it fails for a technical reason, the failure, the fix, and both logs will be reported. The results will be reported whatever they show.

## References

Bissett, P. G., & Logan, G. D. (2011). Balancing cognitive demands: Control adjustments in the stop-signal paradigm. Journal of Experimental Psychology: Learning, Memory, and Cognition, 37(2), 392-404.
Poldrack, R. A., Congdon, E., Triplett, W., Gorgolewski, K. J., Karlsgodt, K. H., Mumford, J. A., Sabb, F. W., Freimer, N. B., London, E. D., Cannon, T. D., & Bilder, R. M. (2016). A phenome-wide examination of neural and cognitive function. Scientific Data, 3, 160110.
Schachar, R. J., Chen, S., Logan, G. D., Ornstein, T. J., Crosbie, J., Ickowicz, A., & Pakulak, A. (2004). Evidence for an error monitoring deficit in attention deficit hyperactivity disorder. Journal of Abnormal Child Psychology, 32(3), 285-293.
