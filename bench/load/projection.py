###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Right-GMRES projection diagnostics and a fixed, counted HIF action."""

import ctypes as ct
from contextlib import contextmanager

import numpy as np
from numpy.linalg import lstsq, norm


@contextmanager
def factor(path, matrix, drop):
    """Wrap the repository's default i32 library (ptrdiff_t CSR pointers)."""
    lib = ct.CDLL(str(path))
    ptr = ct.c_void_p
    vector = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
    lib.lhfdCreateMatrix.argtypes = [ct.c_int, ct.c_size_t, ptr, ptr, vector]
    lib.lhfdCreateMatrix.restype = ptr
    lib.lhfdCreate.argtypes = [ptr, ptr, vector]
    lib.lhfdCreate.restype = ptr
    lib.lhfdSolve.argtypes = [ptr, vector, vector]
    lib.lhfdDestroy.argtypes = lib.lhfdDestroyMatrix.argtypes = [ptr]
    lib.lhfdGetStats.argtypes = [ptr, ptr]
    lib.lhfSetDefaultParams.argtypes = [vector]
    params = np.empty(17)  # LHF_NUMBER_PARAMS in libhifir.h
    if lib.lhfSetDefaultParams(params):
        raise RuntimeError("default parameters")
    params[6] = 0  # verbosity
    if drop is not None:
        params[:2] = drop
    n = matrix.shape[0]
    offsets = np.ascontiguousarray(matrix.indptr, dtype=np.intp)
    indices = np.ascontiguousarray(matrix.indices, dtype=np.int32)
    mat = lib.lhfdCreateMatrix(
        1, n, offsets.ctypes.data, indices.ctypes.data, matrix.data
    )
    if not mat:
        raise RuntimeError("matrix creation")
    handle = None
    try:
        handle = lib.lhfdCreate(mat, None, params)
        stats = (ct.c_size_t * 9)()
        if not handle or lib.lhfdGetStats(handle, stats):
            raise RuntimeError("factorization")

        def apply(b):
            if b.shape != (n,):
                raise ValueError("wrong vector size")
            x = np.empty(n)
            if lib.lhfdSolve(handle, b, x):
                raise RuntimeError("HIF solve")
            apply.calls += 1
            return x

        apply.calls = 0
        yield apply, list(stats), params.tolist()
    finally:
        if handle:
            lib.lhfdDestroy(handle)
        lib.lhfdDestroyMatrix(mat)


def gmres(a, g, b, restart, choose=None, diagnostic=False):
    """Two-pass Arnoldi. Store Z to reuse products, including the policy prefix."""
    beta0 = norm(b)
    if beta0 == 0:
        return {"flag": "zero", "curve": [], "restart": restart}
    x = np.zeros_like(b)
    r = b.copy()
    curve = []
    gap = 0.0
    limit = 6 if diagnostic else 60
    while len(curve) < limit:
        beta = norm(r)
        q = [r / beta]
        z, images = [], []
        h = np.zeros((9, 8))
        target = np.zeros(9)
        target[0] = beta
        j = 0
        while j < restart:
            z.append(g(q[j]))
            w = a @ z[-1]
            if diagnostic:
                images.append(w.copy())
            scale = norm(w)
            for _ in range(2):
                for i, v in enumerate(q):
                    coeff = v @ w
                    h[i, j] += coeff
                    w -= coeff * v
            tail = norm(w)
            h[j + 1, j] = tail
            j += 1
            y = lstsq(h[: j + 1, :j], target[: j + 1], rcond=None)[0]
            trial = x + np.column_stack(z) @ y
            residual = b - a @ trial
            rho = norm(residual) / beta0
            if not np.isfinite(rho):
                raise ArithmeticError("invalid residual")
            curve.append(float(rho))
            if diagnostic:
                image = np.column_stack(images)
                weights = lstsq(image, r, rcond=None)[0]
                direct = norm(r - image @ weights) / beta0
                gap = max(gap, abs(float(direct - rho)))
                if gap > 1e-11:
                    raise ArithmeticError("image projection mismatch")
            breakdown = tail <= 64 * np.finfo(float).eps * scale
            if rho == 0 or (not diagnostic and rho <= 1e-10):
                flag = "converged"
            elif breakdown:
                flag = "breakdown"
            elif len(curve) == limit:
                flag = "diagnostic" if diagnostic else "limit"
            else:
                if len(curve) == 2 and choose is not None:
                    restart = choose(curve)
                q.append(w / tail)
                continue
            return {"flag": flag, "curve": curve, "restart": restart, "gap": gap}
        x, r = trial, residual


def controls():
    """Exercise zeros, breakdown, stagnation, and two projection collisions."""

    def identity(x):
        return x.copy()

    e = np.array([1.0, 0.0])
    eye = np.eye(2)
    swap = eye[::-1]
    outcomes = {
        "zero": gmres(eye, identity, 0 * e, 2),
        "zero_image": gmres(np.diag([0.0, 1.0]), identity, e, 2),
        "happy": gmres(eye, identity, e, 2),
        "swap_continuation": gmres(swap, identity, e, 2, diagnostic=True),
    }
    if [o["flag"] for o in outcomes.values()] != [
        "zero",
        "breakdown",
        "converged",
        "converged",
    ]:
        raise AssertionError(outcomes)
    np.testing.assert_allclose(outcomes["zero_image"]["curve"], [1])
    np.testing.assert_allclose(
        outcomes["swap_continuation"]["curve"], [1, 0], atol=1e-14
    )
    for n in (3, 6):
        a = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
        for i in (0, 1):
            g = np.eye(n)
            if n == 3:
                b = np.eye(n)[0]
                g[2, 1] = i / 2
                np.testing.assert_array_equal(g @ b, b)
                expected = [1 / 5, (1 / 14, 0)[i]]
            else:
                b = np.ones(n)
                b[4 - i :] = -1
                expected = [2 / 5, (13 / 93, 1 / 147)[i]]
            trace = gmres(a, g.__matmul__, b, 2)
            np.testing.assert_allclose(
                np.square(trace["curve"][:2]), expected, atol=1e-14, rtol=1e-13
            )
            outcomes[f"n{n}_{i}"] = trace["curve"][:2]
    return outcomes


if __name__ == "__main__":
    print(controls())
