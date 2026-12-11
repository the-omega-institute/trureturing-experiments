"""Assemble the executable with its pinned operator and native extension."""
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
import sys

source, module, destination = (Path(arg).resolve() for arg in sys.argv[1:])
crate = Path(__file__).resolve().parent
members = {
    'prime_slab_search.py': 'c4c8a6d3784d0fa442974eaec91d300f3f35a16affa89cee65d1210eb4501119',
    'gpu5040/state_store.py': 'a1eda747e24ea792caac30da136e85ba0beac6dc6f08d53880624b8ac6b1f03a',
    'prime_slabs/certify.py': 'd6888215edf92923b2c27dbd2e2a5dc2a18ff1b9e28e45dee80d22a4dfb3285e',
    'prime_slabs/exact.py': 'c125786e2485797c6a9aa3fbcba131e3d5655108d87ed61afd69a367bd70be8c',
    'prime_slabs/gpu.py': '2d2d14ef1400d8b0228ca3001ac8bb88e09ab0b337a51ad2b2ea5b68ef4245f3',
    'prime_slabs/storage.py': '13a36959cfc07b8d52d3af41bf5231ef4e93f6525a7de28a28d238aadf2dcdf5',
}
for name, digest in members.items():
    data = (source / name).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f'operator source mismatch in {name}')
    target = destination / 'lib/operator' / name
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
copyfile(module, destination / '_trureturing_prime_slab_kernel.abi3.so')
command = destination / 'trureturing-prime-slab-kernel.py'
copyfile(crate / 'driver.py', command)
command.chmod(0o755)
