"""Exact certificates for regular constant pencils E x' = A x + f over Q."""
from __future__ import annotations

import re
import sympy as sp

_SCHEMA = "descriptor/1"
_FIELDS = {"schema", "dimension", "shift", "index", "nullities", "infinite_blocks",
           "finite_dimension", "M", "drazin", "finite_projector",
           "algebraic_projector", "state_derivatives"}
_RAT = re.compile(r"(-?(?:0|[1-9][0-9]*))(?:/([1-9][0-9]*))?")


def _check(condition, why):
    if not condition:
        raise ValueError(why)


def _num(x):
    if type(x) is int:
        return sp.Integer(x)
    match = _RAT.fullmatch(x) if type(x) is str else None
    if match is None:
        raise ValueError("expected a JSON integer or rational string a/b with b positive")
    return sp.Rational(int(match[1]), int(match[2] or "1"))


def _natural(x, label):
    _check(type(x) is int and x >= 0, f"invalid {label}")
    return x


def _vector(v, n):
    _check(type(v) is list and len(v) == n, f"expected a vector of length {n}")
    return sp.Matrix([_num(x) for x in v])


def _matrix(m, n):
    _check(type(m) is list and len(m) == n, f"expected {n} rows")
    return sp.Matrix.hstack(*(_vector(row, n) for row in m)).T


def _rows(m):
    return [[str(x) for x in row] for row in m.tolist()]


def _input(req):
    _check(type(req) is dict and {"A", "E"} <= req.keys()
           <= {"A", "E", "order", "forcing", "initial"}, "unexpected or missing request keys")
    _check(type(req["A"]) is list and len(req["A"]) > 0, "empty matrix")
    n = len(req["A"])
    A, E = _matrix(req["A"], n), _matrix(req["E"], n)
    order = _natural(req.get("order", 0), "order")
    trial = _vector(req.get("initial", [0]*n), n)
    return A, E, order, trial


def _forcing(req, n, count):
    if "forcing" not in req:
        return [sp.zeros(n, 1) for _ in range(count)]
    raw = req["forcing"]
    _check(type(raw) is list and len(raw) == count,
           f"need exactly {count} forcing derivative vectors, starting with f(0)")
    return [_vector(v, n) for v in raw]


def _columns(columns, n):
    return sp.Matrix.hstack(*columns) if columns else sp.zeros(n, 0)


def _split(M):
    """Split im M^nu and ker M^nu, with no eigenvalue evaluations."""
    n = M.rows
    nullities = [0]
    power = sp.eye(n)
    while True:
        nxt = power * M
        nullities.append(n - nxt.rank())
        if nullities[-1] == nullities[-2]:
            break
        power = nxt
    r = n - nullities[-1]
    basis = sp.Matrix.hstack(*(power.columnspace() + power.nullspace()))
    inverse = basis.inv()
    D = sp.zeros(n)
    if r:
        block = inverse[:r, :] * M * basis[:, :r]
        D = basis[:, :r] * block.inv() * inverse[:r, :]
    return nullities, D


def build(request: dict) -> dict:
    """Complete consistent ordinary derivatives from a trial state and forcing jet."""
    A, E, order, trial = _input(request)
    n = A.rows
    for shift in range(n + 1):
        B = A - shift*E
        if B.det() != 0:
            break
    else:
        raise ValueError("singular pencil")
    C = B.inv()
    M = C*E
    nullities, D = _split(M)
    nu = len(nullities) - 2
    blocks = []
    for j in range(nu, 0, -1):
        blocks.extend([j] * (2*nullities[j] - nullities[j-1] - nullities[j+1]))
    Q = M*D
    P = sp.eye(n) - Q
    forcing = _forcing(request, n, order + nu)

    # Apply the truncated inverse on the nilpotent subspace to every derivative.
    algebraic = [sp.zeros(n, 1) for _ in range(order+1)]
    terms = [P*C*v for v in forcing]
    for j in range(nu):
        for k in range(order+1):
            algebraic[k] -= terms[k]
        if j + 1 < nu:
            terms = [M*(b - shift*a) for a, b in zip(terms, terms[1:])]

    y = Q*trial
    states = []
    for k in range(order+1):
        states.append([str(x) for x in y + algebraic[k]])
        if k < order:
            y = D*(y+C*forcing[k]) + shift*y
    return dict(schema=_SCHEMA, dimension=n, shift=shift, index=nu,
                nullities=nullities, infinite_blocks=blocks,
                finite_dimension=n-nullities[-1], M=_rows(M), drazin=_rows(D),
                finite_projector=_rows(Q), algebraic_projector=_rows(P),
                state_derivatives=states)


def _domains(E, A):
    """Eliminate one successor at a time in the original homogeneous pencil."""
    n = A.rows
    S = sp.eye(n)
    codims = [0]
    while True:
        Z = _columns((E*S).T.nullspace(), n)
        S = _columns((Z.T*A).nullspace(), n)
        codims.append(n - S.cols)
        if codims[-1] == codims[-2]:
            return codims


def _check_extension(E, A, last, forcing):
    """Direct affine prolongation. Unknowns are the next nu state derivatives."""
    if not forcing:
        return
    n, nu = A.rows, len(forcing)
    L = sp.zeros(n*nu)
    for j in range(nu):
        start = j*n
        L[start:start+n, start:start+n] = E
        if j:
            L[start:start+n, start-n:start] = -A
    rhs = sp.Matrix.vstack(A*last+forcing[0], *forcing[1:])
    _check(L.cols not in L.row_join(rhs).rref()[1], "terminal jet cannot be prolonged")


def verify(request: dict, result: dict) -> None:
    """Check the certificate using Drazin identities and independent DAE elimination."""
    A, E, order, trial = _input(request)
    n = A.rows
    _check(type(result) is dict and result.keys() == _FIELDS, "invalid certificate keys")
    _check(result["schema"] == _SCHEMA, "wrong certificate schema")
    _check(_natural(result["dimension"], "dimension") == n, "dimension mismatch")
    s = _natural(result["shift"], "shift")
    _check(s <= n and (A-s*E).det() != 0 and all((A-j*E).det() == 0 for j in range(s)),
           "invalid shift or singular pencil")
    expected = _domains(E, A)
    nu = len(expected) - 2
    _check(_natural(result["index"], "index") == nu, "incorrect index")
    profile = result["nullities"]
    _check(type(profile) is list and all(type(x) is int for x in profile)
           and profile == expected, "prolongation codimensions disagree")
    _check(_natural(result["finite_dimension"], "finite dimension") == n-expected[-1],
           "wrong finite dimension")
    blocks = result["infinite_blocks"]
    _check(type(blocks) is list and all(type(x) is int and 1 <= x <= nu for x in blocks)
           and blocks == sorted(blocks, reverse=True)
           and all(sum(min(j, b) for b in blocks) == d for j, d in enumerate(expected)),
           "invalid infinite block lengths")

    M, D, Q, P = (_matrix(result[name], n) for name in
                  ("M", "drazin", "finite_projector", "algebraic_projector"))
    I, O = sp.eye(n), sp.zeros(n)
    _check((A-s*E)*M == E, "wrong shifted matrix")
    _check(D*M == M*D and D*M*D == D and (M**(nu+1))*D == M**nu, "invalid Drazin inverse")
    _check(Q == M*D and P+Q == I and P*Q == Q*P == O and P*P == P and Q*Q == Q
           and P.rank() == expected[-1] and (M**nu)*P == O, "invalid projectors")

    forcing = _forcing(request, n, order + nu)
    states = result["state_derivatives"]
    _check(type(states) is list and len(states) == order+1, "wrong number of derivatives")
    x = [_vector(v, n) for v in states]
    _check(Q*(x[0]-trial) == sp.zeros(n, 1), "free initial component changed")
    for k in range(order):
        _check(E*x[k+1] == A*x[k]+forcing[k], f"DAE residual at derivative {k}")
    _check_extension(E, A, x[-1], forcing[order:])


def examples() -> dict:
    """Small exact cases, including a strictly equivalent mixed pencil."""
    # L diag(I_2, N_2, 0) R and L diag(0,1,1,1,1) R.
    L = sp.eye(5)
    L[0, 2], L[2, 4], L[3, 1] = 2, -1, sp.Rational(1, 2)
    R = sp.eye(5)
    R[1, 4], R[2, 0], R[4, 3] = -1, 1, 3
    E = sp.diag(1, 1, 0, 0, 0)
    E[2, 3] = 1
    return {
        "descriptor-forced-jet": dict(A=[[1, 0], [0, 1]], E=[[0, 1], [0, 0]],
                                     order=2, forcing=[[0, 0], [0, 0], [0, 1], [0, 0]]),
        "descriptor-mixed": dict(E=_rows(L*E*R), A=_rows(L*sp.diag(0, 1, 1, 1, 1)*R),
                                 initial=[1, -1, 3, 2, "1/3"], order=3,
                                 forcing=[[j, j+1, "1/2", 2*j, -1] for j in range(5)]),
    }
