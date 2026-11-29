"""Memory measurement for KnotJob runs (decision of 27 Nov 2026: every big run records what it used, from then on).
gc_flags(name)      JVM flags writing a GC log to NAME (relative to the run's working directory), without rotation.
peak_after_gc(path) largest heap occupancy right after a garbage collection in that log, in MB (None: no collection).
                    Roughly the smallest -Xmx that works (choose about 25 % more). A slight overestimate: a young
                    collection can leave old garbage in place.
rss_mb(pid)         current resident memory of a process in MB (ps); sampled during a run, the maximum is the peak
                    memory of the whole process (heap + JVM overhead), which decides how many runs fit side by side.
java_version(java)  e.g. 'java 25.0.5.1'."""
import re, subprocess

GC = re.compile(r'(\d+)([KMG])->(\d+)([KMG])\(\d+[KMG]\)')
UNIT = {'K': 1 / 1024, 'M': 1, 'G': 1024}
_VER = {}


def gc_flags(name):
    return [f'-Xlog:gc:file={name}:uptime:filecount=0']


def peak_after_gc(path):
    best = None
    try:
        with open(path, errors='replace') as fh:
            for line in fh:
                m = GC.search(line)
                if m:
                    v = int(m.group(3)) * UNIT[m.group(4)]
                    best = v if best is None or v > best else best
    except OSError:
        return None
    return best


def rss_mb(pid):
    try:
        out = subprocess.run(['ps', '-o', 'rss=', '-p', str(pid)], capture_output=True, text=True).stdout.strip()
        return int(out) / 1024 if out else 0
    except (OSError, ValueError):
        return 0


def java_version(java):
    if java not in _VER:
        err = subprocess.run([java, '-version'], capture_output=True, text=True).stderr
        m = re.search(r'version "([^"]+)"', err)
        _VER[java] = f'java {m.group(1)}' if m else 'java ?'
    return _VER[java]
