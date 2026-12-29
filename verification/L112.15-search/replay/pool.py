"""Run the jobs of a list with at most N at once, starting a job only while enough memory is free."""
import subprocess, sys, time, os
jobs = [l.rstrip('\n').split('\t', 1) for l in open(sys.argv[1]) if l.strip()]
n, need_gb, logdir = int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
limit = float(sys.argv[5]) if len(sys.argv) > 5 else 0
os.makedirs(logdir, exist_ok=True)
def avail():
    for l in open('/proc/meminfo'):
        if l.startswith('MemAvailable'): return int(l.split()[1]) / 2**20
running, status = {}, open(os.path.join(logdir, 'status.tsv'), 'a')
queue = list(jobs)
while queue or running:
    for p in [p for p in running if p.poll() is not None]:
        name, t0 = running.pop(p)
        status.write(f'{name}\t{p.returncode}\t{time.time()-t0:.1f}\n'); status.flush()
    if queue and len(running) < n and (not running or avail() > need_gb):
        name, cmd = queue.pop(0)
        argv = (['timeout', str(limit)] if limit else []) + ['bash', '-o', 'pipefail', '-c', cmd]
        log = open(os.path.join(logdir, name + '.log'), 'w')
        running[subprocess.Popen(argv, stdout=log, stderr=subprocess.STDOUT)] = (name, time.time())
        time.sleep(1); continue
    time.sleep(2)
