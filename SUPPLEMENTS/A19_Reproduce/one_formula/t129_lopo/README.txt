Follow-up after publication (SA73, 2 December 2026, 06:50 to 07:00 PST). Not in the paper.
PROTOCOL_T129.txt (SHA-256 8ccdabfc9a73ca8a..., before any fit). lopo129.py -> res129.json, run129.log.
Train the three backbone numbers (A, B, C) on five kinds of system, score the sixth; M_t re-set by the paper's own step.
Baseline (published A, B, C, scored the same way): disks 0.1495, dwarfs 0.3639, early types 0.1851, MaNGA 0.1160,
CLASH centers 0.1020, CLASH outer 0.1002 (M_t 10^11.339).
Held out, fit on the other five: disks 0.2276 (loss, +0.078), dwarfs 0.3746 (loss, +0.011), early types 0.1931 (tie,
+0.008), MaNGA 0.1161, CLASH 0.1020 and 0.1004 (ties). Gains 0, ties 4, losses 2: a broader fit is NOT supported.
Fit on all six (in-sample): A, B, C = 11.550, 0.900, -1.019, M_t 10^11.285: dwarfs 0.344 but disks 0.159; it trades
disks for dwarfs. The cluster rows barely depend on A, B, C.
Reading: fitting on more kinds of system does not predict a kind left out better than fitting on disks alone; the
disk-only fit is as general as these data allow. A point for a referee reply.
