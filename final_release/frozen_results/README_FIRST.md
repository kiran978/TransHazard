# TransHazard R6I — Final consolidation

No retraining. No new evidence. Original reviewer status preserved. The archived audit passed for 976 prediction rows, 244 split rows and 48 tested metric rows across three overlapping runs (not independent samples). Windows_console_metrics.csv contains 24 local console-transcribed fixed-cohort rows; individual Windows predictions are not present in this environment. Run the read-only verification below before using those metrics as the final manuscript reference.

From the project root in PowerShell, after extracting this ZIP into `TransHazard_R6I_Results_Freeze`:

```powershell
py -3.10 .\TransHazard_R6I_Results_Freeze\audit_r6i.py --source .\TransHazard_R6H_Expansion --out .\TransHazard_R6I_Results_Freeze\local_audit --check-windows-console
```

The input must be your already executed R6H expansion directory, not the archived snapshot. It will not train models or modify your old outputs. It checks saved predictions, split memberships, original evaluation IDs/targets, metrics, and source hashes. If a check fails, retain the source files unchanged and send the exact error; do not rerun training just to obtain a pass. To independently repeat the archived audit, use `--source .\TransHazard_R6I_Results_Freeze\archived_source --out .\TransHazard_R6I_Results_Freeze\archived_repeat` without `--check-windows-console`.

Send the local R6I_STATUS.json and local R6I_Fixed_Cohort_Recomputed.csv for R6J. The current report is manuscript-facing, not a submission-ready manuscript. The package contains internal audit data; public release requires review of privacy/permissions.
