"""Lock the GSE22058 replication addendum (R1): record its SHA-256 and the time. Run once, after reading and approving the addendum.

    python lock_addendum_gse22058.py
"""
import datetime as dt
import hashlib
import os
import sys

PLAN = os.path.join("data", "gse22058_replication", "ADDENDUM_R1_GSE22058_2026-11-23.md")
LOCK = os.path.join("data", "gse22058_replication", "addendum_lock.txt")

if not os.path.exists(PLAN):
    sys.exit(f"Plan not found: {PLAN}")
if os.path.exists(LOCK):
    sys.exit(f"Already locked:\n{open(LOCK, encoding='utf-8').read()}")
h = hashlib.sha256(open(PLAN, "rb").read()).hexdigest()
stamp = dt.datetime.now().isoformat(timespec="seconds")
with open(LOCK, "w", encoding="utf-8") as f:
    f.write(f"plan: {PLAN}\nsha256: {h}\nlocked_at: {stamp}\n")
print(f"Locked {PLAN}\nsha256 {h}\nat {stamp}\nWrite the first 12 characters of the sha256 and the time in your notebook.")
