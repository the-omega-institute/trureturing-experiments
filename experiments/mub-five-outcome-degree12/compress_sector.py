import sys,pathlib,numpy as np
p=pathlib.Path(__file__).resolve().parent;b=sys.argv[1]
for m in sorted(p.glob(f'secG{b}_*.meta')):
 z=m.with_suffix('');l,den,nnz=map(int,m.read_text().split())
 ptr=np.fromfile(str(z)+'.ptr',dtype=np.uint64);idx=np.fromfile(str(z)+'.idx',dtype=np.uint32)
 r=np.fromfile(str(z)+'.r',dtype=np.int32);i=np.fromfile(str(z)+'.i',dtype=np.int32)
 assert len(ptr)==l*(l+1)//2+1 and ptr[-1]==nnz==len(idx)==len(r)==len(i)
 np.savez_compressed(str(z)+'.npz',ptr=ptr.astype(np.uint32),idx=idx,r=r,i=i,l=l,den=den)
 for ext in ['.ptr','.idx','.r','.i']:pathlib.Path(str(z)+ext).unlink()
 print(z.name,l,nnz,flush=True)
