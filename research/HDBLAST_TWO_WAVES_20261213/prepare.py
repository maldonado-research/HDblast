"""Check four unmodified inputs. Optionally compare with the complete prior release."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys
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
            'dbd99451349777d64fdaa5fc1a91a96f648f46c80e13347001e0c593255a00a0')
        with ZipFile(BytesIO(parent)) as prev:
            earlier=verified(prev.read('previous/HDBLAST_FIRST_SCREENING_20261212.zip'),
                '226c7a7cd6ee54891ab45d6a6de128623d26d43dd4468024625be8f6cfe7e001')
            with ZipFile(BytesIO(earlier)) as old:
                for name,data in inputs.items():
                    original=old.read(name[5:]) if name.startswith('base/') else prev.read(name)
                    if original!=data:
                        raise ValueError(name)
        print('All four inputs match the two prior archives byte for byte.')
    for name,data in inputs.items():
        dest=BASE/name
        dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.exists():
            dest.write_bytes(data)
        if dest.read_bytes()!=data:
            raise ValueError(name)
    print('Verified both incident histories, the earlier trajectories and the speed envelopes.')
