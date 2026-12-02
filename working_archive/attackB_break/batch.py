"""Run a list of jobs (command lines) with at most NPROC worker processes.

  python batch.py JOBFILE NPROC
JOBFILE: one command per line (arguments after 'python').  Output of each job is appended
to the log named by its last argument + '.out'.
"""
import subprocess
import sys
import time

jobs = [l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
nproc = int(sys.argv[2])
running = []
t0 = time.time()
while jobs or running:
    while jobs and len(running) < nproc:
        cmd = jobs.pop(0)
        args = cmd.split()
        out = open(args[-1] + '.out', 'a')
        running.append((subprocess.Popen([sys.executable] + args, stdout=out, stderr=subprocess.STDOUT), out, cmd))
    still = []
    for pr, out, cmd in running:
        if pr.poll() is None:
            still.append((pr, out, cmd))
        else:
            out.close()
            print('%7.0fs done (%d): %s' % (time.time() - t0, pr.returncode, cmd), flush=True)
    running = still
    time.sleep(1)
print('all done %.0fs' % (time.time() - t0))
