"""Arithmetic bindings adapted from the preceding local certificate. Python 3 on 64-bit Linux, GNU MPFI and MPFR.
Default Debian LP64 ABI: MPFR precision and exponent are signed long.
Used by xi_oracle.py to evaluate functions with outward rounding.
"""
import ctypes as C
from ctypes.util import find_library
from fractions import Fraction

if C.sizeof(C.c_long) != 8 or C.sizeof(C.c_void_p) != 8:
    raise RuntimeError("This binding requires the 64-bit Linux LP64 ABI.")
mpfi = C.CDLL(find_library("mpfi") or "libmpfi.so.0")
mpfr = C.CDLL(find_library("mpfr") or "libmpfr.so.6")


class Real(C.Structure):
    _fields_ = [("precision", C.c_long), ("sign", C.c_int), ("exponent", C.c_long),
                ("limbs", C.POINTER(C.c_ulong))]


class Interval(C.Structure):
    _fields_ = [("left", Real), ("right", Real)]


P = C.POINTER(Interval)


def bind(name, arguments, result=C.c_int):
    fn = getattr(mpfi, "mpfi_" + name)
    fn.argtypes = arguments
    fn.restype = result
    return fn


init = bind("init2", [P, C.c_ulong], None)
clear = bind("clear", [P], None)
set_int = bind("set_si", [P, C.c_long])
pi_value = bind("const_pi", [P])
add = bind("add", [P, P, P])
sub = bind("sub", [P, P, P])
mul = bind("mul", [P, P, P])
scale = bind("mul_ui", [P, P, C.c_ulong])
divide = bind("div_ui", [P, P, C.c_ulong])
minus = bind("neg", [P, P])
exp = bind("exp", [P, P])
cos = bind("cos", [P, P])
sin = bind("sin", [P, P])
cosh = bind("cosh", [P, P])
hull = bind("interv_d", [P, C.c_double, C.c_double])
bounded = bind("bounded_p", [P])
is_nan = bind("nan_p", [P])
mpfr.mpfr_get_d.argtypes = [C.POINTER(Real), C.c_int]
mpfr.mpfr_get_d.restype = C.c_double
strict_positive = C.CFUNCTYPE(C.c_int, P).in_dll(mpfi, "mpfi_is_strictly_pos")


