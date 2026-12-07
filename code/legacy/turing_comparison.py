"""Exercise the explicit Turing isolator in the python-flint 0.9.0 Linux wheel."""
import ctypes as ct
from pathlib import Path
from time import process_time
import json
import flint
from classical_comparison import roots, REG, parse


def load():
    if flint.__version__ != '0.9.0' or ct.sizeof(ct.c_long)!=8:
        raise RuntimeError('Tested with the 0.9.0 Linux LP64 wheel')
    directory=Path(flint.__file__).resolve().parent.parent/'python_flint.libs'
    lib=ct.CDLL(str(next(directory.glob('libflint*.so*'))))
    ptr=ct.c_void_p
    for name, args, result in [
        ('arf_init',[ptr],None), ('arf_clear',[ptr],None),
        ('fmpz_init',[ptr],None), ('fmpz_clear',[ptr],None),
        ('fmpz_set_si',[ptr,ct.c_long],None),
        ('arf_cmp_d',[ptr,ct.c_double],ct.c_int),
        ('_acb_dirichlet_isolate_turing_hardy_z_zero',[ptr,ptr,ptr],None)]:
        fn=getattr(lib,name)
        fn.argtypes=args
        fn.restype=result
    return lib


def compare_index(lib, index, lower, upper):
    # Aligned storage exceeds the FLINT LP64 arf_struct size. Native routines own its limbs.
    a,b=(ct.c_long*32)(),(ct.c_long*32)()
    n=ct.c_long()
    for q in (lower,upper):
        assert q==float(q)  # Exact dyadic thresholds for arf_cmp_d.
    lib.arf_init(a); lib.arf_init(b); lib.fmpz_init(ct.byref(n))
    try:
        lib.fmpz_set_si(ct.byref(n),index)
        lib._acb_dirichlet_isolate_turing_hardy_z_zero(a,b,ct.byref(n))
        if index==2:
            assert lib.arf_cmp_d(a,float(lower))<=0 and lib.arf_cmp_d(b,float(upper))>=0
        else:
            assert lib.arf_cmp_d(a,float(upper))>0
    finally:
        lib.arf_clear(a); lib.arf_clear(b); lib.fmpz_clear(ct.byref(n))


if __name__=='__main__':
    lib=load()
    rows=[]
    for _ in range(3):
        start=process_time()
        boxes=[(parse(b['low']),parse(b['high'])) for b in REG['root_boxes']]
        for n in (2,3):
            compare_index(lib,n,*boxes[1])
        brackets=roots(boxes)
        rows.append(dict(cpu_seconds=process_time()-start,indices=[2,3],counts=[1,0,1],
                         brackets=brackets,backend='_acb_dirichlet_isolate_turing_hardy_z_zero'))
    out=Path(__file__).resolve().parents[1]/'results'/'turing_comparison.json'
    out.write_text(json.dumps(rows,indent=2,default=str)+'\n')
    print(rows[0]['cpu_seconds'])
