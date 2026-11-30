#!/usr/bin/env python3
"""Restore the exact CPcap display samples from the checked-in manifest.

Only reads the remote source; does not resample, relax, or change metadata.
Run from any directory. Requires Python 3 and SSH on both machines.

  python3 scripts/extract_cpcap_samples.py
  python3 scripts/extract_cpcap_samples.py --output /tmp/cpcap-restore

--root is the remote CPcap directory, not its parent. A different source must
contain the same files and checksums. Existing differing output requires
--overwrite; identical output is left untouched.
"""

import argparse
import base64
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys


PROJECT = Path(__file__).resolve().parents[1]
REMOTE_READER = """
import base64, json
from pathlib import Path
root = Path(request['root']).expanduser().resolve(strict=True)
result = {}
for name in request['files']:
    path = (root / name).resolve(strict=True)
    path.relative_to(root)
    result[name] = base64.b64encode(path.read_bytes()).decode('ascii')
print(json.dumps(result))
"""


def relative_path(value):
    path = PurePosixPath(value)
    if path.is_absolute() or '..' in path.parts or not path.parts:
        raise ValueError(f'Expected a relative path without traversal: {value}')
    return path


def restore(args):
    if args.host.startswith('-') or not re.fullmatch(r'[A-Za-z0-9_.:@-]+', args.host):
        raise ValueError('Invalid SSH host; use user@hostname or an SSH config alias')
    manifest = json.loads(args.manifest.read_text(encoding='utf-8'))
    conformers = [c for cap in manifest for c in cap['conformers']]
    for cap in manifest:
        source_dir = relative_path(cap['sourceDirectory'])
        if source_dir.parts[0] != 'CPcap':
            raise ValueError(f'Unexpected sourceDirectory: {source_dir}')
        for conformer in cap['conformers']:
            source = relative_path(conformer['sourceFile'])
            if source.parent != PurePosixPath(*source_dir.parts[1:]):
                raise ValueError(f'Source directory mismatch: {source}')

    request = {'root': args.root, 'files': [c['sourceFile'] for c in conformers]}
    # Source paths travel as a Python string literal on stdin, never in the
    # remote shell command. SSH receives only the fixed command "python3 -".
    program = 'request = ' + repr(request) + '\n' + REMOTE_READER
    result = subprocess.run(
        ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=15',
         args.host, 'python3 -'],
        input=program.encode('utf-8'), capture_output=True, check=True,
        timeout=120,
    )
    remote_files = json.loads(result.stdout)
    outputs = {}
    for cap in manifest:
        combined = []
        for conformer in cap['conformers']:
            data = base64.b64decode(remote_files[conformer['sourceFile']], validate=True)
            digest = hashlib.sha256(data).hexdigest()
            if digest != conformer['sha256']:
                raise ValueError(f'Source checksum mismatch: {conformer["sourceFile"]}')
            outputs[str(relative_path(conformer['file']))] = data
            # Exactly the same newline normalization as the original export.
            combined.append(data.decode('utf-8').rstrip() + '\n')
        outputs[str(relative_path(cap['file']))] = ''.join(combined).encode('utf-8')

    destination = args.output.resolve()
    pending = []
    for name, data in outputs.items():
        path = (destination / name).resolve()
        path.relative_to(destination)
        if path.exists():
            if path.read_bytes() == data:
                continue
            if not args.overwrite:
                raise ValueError(f'Refusing to overwrite differing file: {path}; use --overwrite')
        pending.append((path, data))

    # Validate every source checksum and every destination before writing any.
    for path, data in pending:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    print(f'Verified {len(conformers)} source conformers; '
          f'wrote {len(pending)} files; kept {len(outputs) - len(pending)} identical files. '
          'Manifest unchanged.')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--host', default='yangziyi@10.0.0.46')
    parser.add_argument('--root', default='~/Projects/SideProjects/ThioEtherPostProcessing/CPcap',
                        help='Remote CPcap directory')
    parser.add_argument('--manifest', type=Path, default=PROJECT / 'assets/data/cpcap.json')
    parser.add_argument('--output', type=Path, default=PROJECT,
                        help='Output project root; preserves assets/structures/cpcap paths')
    parser.add_argument('--overwrite', action='store_true',
                        help='Replace differing local files after source checksum validation')
    args = parser.parse_args()
    try:
        restore(args)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        if isinstance(exc, subprocess.CalledProcessError):
            print(exc.stderr.decode('utf-8', errors='replace'), file=sys.stderr)
        parser.exit(1, f'Error: {exc}\n')


if __name__ == '__main__':
    main()
