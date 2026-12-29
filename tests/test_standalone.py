"""Run the Node solver/evaluator on the bytes actually embedded in the HTML."""
import base64
import csv
import gzip
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

html = Path('web/rnanvil_standalone.html').read_text()
with tempfile.TemporaryDirectory() as temp:
    root = Path(temp)
    (root/'web/wasm').mkdir(parents=True)
    (root/'examples').mkdir()
    for version, name in [(1, 'rnanvil'), (2, 'rnanvil_v2')]:
        for kind, ext in [('glue', 'js'), ('wasm', 'wasm')]:
            data = re.search(f'id="rnanvil-{kind}-v{version}-gz">([^<]+)', html)
            blob = gzip.decompress(base64.b64decode(data[1]))
            path = Path(f'web/wasm/{name}.{ext}')
            assert blob == path.read_bytes()
            (root/path).write_bytes(blob)
    shutil.copy('web/test_wasm.mjs', root/'web')
    with open('examples/sample_puzzles.csv') as src, (root/'examples/sample_puzzles.csv').open('w') as dst:
        rows = csv.DictReader(src)
        out = csv.DictWriter(dst, fieldnames=rows.fieldnames)
        out.writeheader()
        seen = set()
        for row in rows:
            if row['folder'] not in seen:
                seen.add(row['folder'])
                out.writerow(row)
        assert len(seen) == 5
    subprocess.run(['node', root/'web/test_wasm.mjs'], check=True)
