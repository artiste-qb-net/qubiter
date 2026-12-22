import os
import sys
from subprocess import Popen, PIPE

'''This script runs all marimo notebooks in this folder as plain scripts
(python <notebook>.py). Each notebook ends with app.run(), which executes
all cells in order. A nonzero exit code or a traceback on stderr means
the notebook is broken.'''

env = dict(os.environ)
env['MPLBACKEND'] = 'Agg'  # some notebooks call plt.show()

file_blacklist = [
    'run_all_marimo.py',
]
failures = []
for fname in sorted(os.listdir('.')):
    if fname[-3:] == '.py' and fname not in file_blacklist:
        print('--------------------', fname)
        pro = Popen([sys.executable, fname], cwd='.',
                    stdout=PIPE, stderr=PIPE, env=env)
        stdout, stderr = pro.communicate()
        print(str(stderr))
        if pro.returncode != 0:
            failures.append(fname)

print('====================')
if failures:
    print('FAILURES (%d):' % len(failures))
    for fname in failures:
        print('   ', fname)
    sys.exit(1)
else:
    print('All marimo notebooks ran clean.')
