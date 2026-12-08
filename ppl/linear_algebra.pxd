from __future__ import absolute_import

from cpython.long cimport PyLong_FromLong
from gmpy2 cimport GMPy_MPZ_From_mpz

from .ppl_decl cimport *

cdef class Variable(object):
    cdef PPL_Variable *thisptr

cdef class Variables_Set(object):
    cdef PPL_Variables_Set *thisptr

cdef class Linear_Expression(object):
    cdef PPL_Linear_Expression *thisptr

cdef PPL_Coefficient PPL_Coefficient_from_pyobject(c) except *

cdef inline object PPL_Coefficient_to_int(const PPL_Coefficient& x):
    # A coefficient that fits a C long (the type of the platform), the
    # common case, skips the mpz object of gmpy2.
    if mpz_fits_slong_p(x.get_mpz_t()):
        return PyLong_FromLong(mpz_get_si(x.get_mpz_t()))
    # Beyond a long, an mpz is built to be converted.
    return int(GMPy_MPZ_From_mpz(x.get_mpz_t()))
