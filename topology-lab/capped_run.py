"""Run a command and kill its whole process tree if resident memory passes a cap.
Usage: python3 capped_run.py <cap_gb> <timeout_s> <cmd> [args...]"""
import subprocess, sys, time, os, signal
cap_kb = float(sys.argv[1]) * 1024 * 1024; timeout = float(sys.argv[2]); cmd = sys.argv[3:]
p = subprocess.Popen(cmd, start_new_session=True)
t0 = time.time(); peak = 0
def _kb(tok):
    tok = tok.rstrip("+-")
    mult = {"B": 1/1024, "K": 1, "M": 1024, "G": 1048576}.get(tok[-1], None)
    return float(tok[:-1]) * mult if mult else 0.0
def tree_rss(root):
    """Memory footprint (anonymous + compressed, as Activity Monitor shows it) of the process tree, in KB.
    Resident size is not used: it counts memory-mapped library files, which are not a cost."""
    out = subprocess.run(["top", "-l", "1", "-stats", "pid,ppid,mem"], capture_output=True, text=True).stdout
    rows = []
    for l in out.splitlines():
        t = l.split()
        if len(t) == 3 and t[0].isdigit() and t[1].isdigit():
            rows.append((int(t[0]), int(t[1]), _kb(t[2])))
    kids = {}
    for pid, ppid, _ in rows: kids.setdefault(ppid, []).append(pid)
    mem = {pid: m for pid, _, m in rows}
    tot, stack = 0, [root]
    while stack:
        x = stack.pop(); tot += mem.get(x, 0); stack.extend(kids.get(x, []))
    return tot
while p.poll() is None:
    r = tree_rss(p.pid); peak = max(peak, r)
    if r > cap_kb or time.time() - t0 > timeout:
        os.killpg(p.pid, signal.SIGKILL)
        print("CAPPED_RUN: killed (footprint %.2f GB, %.0f s)" % (r / 1048576, time.time() - t0)); sys.exit(137)
    time.sleep(0.5)
print("CAPPED_RUN: exit %d, peak footprint %.2f GB, %.0f s" % (p.returncode, peak / 1048576, time.time() - t0))
sys.exit(p.returncode)
