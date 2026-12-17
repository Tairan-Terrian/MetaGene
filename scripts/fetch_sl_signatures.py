"""Fetch iLINCS HT29 shRNA consensus landmarks to a tar stream. Optional source refresh."""
from concurrent.futures import ThreadPoolExecutor
import io
import json
import re
import sys
import tarfile
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen

BASE = 'https://www.ilincs.org/'


def fetch(url, payload=None):
    body = None if payload is None else json.dumps(payload).encode()
    for attempt in range(5):
        try:
            request = Request(BASE + url, data=body, headers={'User-Agent': 'curl/8.7.1', 'Content-Type': 'application/json'})
            with urlopen(request, timeout=40) as stream:
                return stream.read()
        except OSError:
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)


def signature(record):
    sid = record['signatureid']
    if not re.fullmatch(r'LINCSKD_\d+', sid):
        raise ValueError(sid)
    result = json.loads(fetch('api/ilincsR/downloadSignature', {'sigID': sid, 'display': False}))
    stem = result['data'][0]
    if not re.fullmatch(r'[\w.-]+', stem):
        raise ValueError(stem)
    content = fetch('tmp/' + stem + '.xls')
    if len(content.splitlines()) != 979 or not content.splitlines()[1].startswith(sid.encode() + b'\t'):
        raise ValueError('Incomplete iLINCS result for ' + sid)
    return sid + '.tsv', content


def main():
    genes = sorted(set(sys.stdin.read().split()))
    if not genes or any(not re.fullmatch(r'[A-Z0-9_-]+', g) for g in genes):
        raise ValueError('Pipe the target gene symbols, separated by whitespace, to this script.')
    query = {'where': {'libraryid': 'LIB_6', 'cellline': 'HT29', 'compound': {'inq': genes}},
             'fields': ['compound', 'signatureid', 'lincsSigID']}
    meta = json.loads(fetch('api/SignatureMeta?' + urlencode({'filter': json.dumps(query)})))
    meta = sorted([r for r in meta if r['compound'] in genes and
                   r['lincsSigID'].startswith('CGS001_HT29_96H:')], key=lambda r: r['compound'])
    if not meta or len(meta) != len(set(r['compound'] for r in meta)):
        raise ValueError('Empty or duplicate HT29 signatures.')
    with tarfile.open(mode='w|', fileobj=sys.stdout.buffer) as archive:
        def emit(name, content):
            entry = tarfile.TarInfo(name)
            entry.size = len(content)
            archive.addfile(entry, io.BytesIO(content))
        emit('ilincs.json', json.dumps(meta, sort_keys=True, indent=2).encode())
        with ThreadPoolExecutor(max_workers=3) as pool:
            for name, content in pool.map(signature, meta):
                emit(name, content)
                print(name, file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
