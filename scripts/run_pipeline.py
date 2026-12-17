"""Run the full HT29 synergy with protein markers, response proxies and cross-study checks."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metagene.reproducibility import resolve_devices


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--devices', nargs='+', help='CUDA devices or cpu, automatically selected by default.')
    args = parser.parse_args()
    environment = dict(os.environ, METAGENE_DEVICES=' '.join(resolve_devices(args.devices)))
    scripts = ['prepare_sl_labels.py', 'run_sl_experiments.py', 'deliver_sl.py',
               'screen_sl_markers.py', 'screen_sl_response.py',
               'benchmark_sl_joint.py', 'analyze_sl.py', 'audit_sl.py',
               'make_sl_report.py', 'finalize_sl_release.py']
    for script in scripts:
        subprocess.run([sys.executable, '-u', str(ROOT/'scripts'/script)],
                       cwd=ROOT, env=environment, check=True)


if __name__ == '__main__':
    main()
