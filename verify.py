"""From this directory run python3 -B verify.py. Refuse disabled assertions.

Runs build_tables.py --test, then every script in checks/ one at a time, and
compares each script's standard output byte for byte with its log in checks/.
Prints the SHA-256 of each output and the wall time of each script.
"""
import hashlib, pathlib, subprocess, sys, time
base = pathlib.Path(__file__).resolve().parent
root = base / 'checks'
NAMES = set('binned_max bracket calibrate design epochs exchange finite full_grid gridtest '
            'inversions precision refine sampling scores stability top_two'.split())


def run(path):
    start = time.time()
    outcome = subprocess.run([sys.executable, '-B', path.name], cwd=root, stdout=subprocess.PIPE, check=True)
    if outcome.stdout != path.with_suffix('.txt').read_bytes():
        raise RuntimeError(f'Unexpected output: {path.name}')
    return hashlib.sha256(outcome.stdout).hexdigest(), time.time() - start


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions.')
    if {x.stem for x in root.glob('*.py')} != NAMES:
        raise RuntimeError('Unexpected verification inventory')
    subprocess.run([sys.executable, '-B', 'build_tables.py', '--test'], cwd=base, check=True)
    for path in sorted(root.glob('*.py')):
        digest, seconds = run(path)
        print('PASS', path.name, digest, f'{seconds:.0f} s', flush=True)
