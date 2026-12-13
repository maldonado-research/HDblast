"""Check four unmodified inputs. Optionally compare with the complete prior release."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys,json
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
STORED=ROOT/'previous'
BASE=ROOT/'base'


def verified(data,digest):
    if sha256(data).hexdigest()!=digest:
        raise ValueError('Unexpected input digest')
    return data


if __name__=='__main__':
    inputs={}
    with ZipFile(STORED/'inputs.zip') as z:
        for line in (STORED/'SHA256SUMS').read_text().splitlines():
            digest,name=line.split('  ',1)
            inputs[name]=verified(z.read(name),digest)
    if set(inputs)!={'lower0.json','lower1.json','base/input.json','base/runs.json'}:
        raise ValueError('Unexpected input set')
    if len(sys.argv)>1:
        parent=verified(Path(sys.argv[1]).read_bytes(),
            'dfb3ca978f227df0e5cafb7b528571ab4eee6054ab64f25b30ac59ddffe9d7c5')
        with ZipFile(BytesIO(parent)) as prev:
            if prev.read('previous/inputs.zip')!=(STORED/'inputs.zip').read_bytes():
                raise ValueError('prior inputs')
            original=json.loads(prev.read('results.json'))
            subset=json.loads((STORED/'reference.json').read_text())
            for key,values in subset.items():
                if any(original[key]['end'][k]!=v for k,v in values.items()):
                    raise ValueError(key)
        print('All four input files and reference events match the parent edition.')
    for name,data in inputs.items():
        dest=BASE/name
        dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.exists():
            dest.write_bytes(data)
        if dest.read_bytes()!=data:
            raise ValueError(name)
    print('Verified both incident histories, the earlier trajectories and the speed envelopes.')
