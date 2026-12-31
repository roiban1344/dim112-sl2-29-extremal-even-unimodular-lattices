"""Final status of a replay: every job of the lists has exit status 0 in logs/status.tsv or, after a failure, in
retry/status.tsv; the lists have 408 different names (407 searches and the check of the fixed matrices and records).

  python3 check_status.py OUT jobs1.tsv jobs2.tsv jobs3.tsv jobs4.tsv
"""
import os
import sys

out = sys.argv[1]
jobs = [l.split('\t')[0] for f in sys.argv[2:] for l in open(f) if l.strip()]


def status(directory):
    p = os.path.join(out, directory, 'status.tsv')
    return {l.split('\t')[0]: l.split('\t')[1] for l in open(p) if l.strip()} if os.path.exists(p) else {}


first, second = status('logs'), status('retry')
failed = [j for j in jobs if first.get(j) != '0' and second.get(j) != '0']
print(len(jobs), 'jobs,', len(jobs) - len(failed), 'with exit status 0;', 'not completed:', failed)
sys.exit(0 if not failed and len(jobs) == len(set(jobs)) == 408 else 1)
