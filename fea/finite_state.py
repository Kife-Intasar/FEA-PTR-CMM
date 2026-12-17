
from itertools import permutations
from .exact import mat, vec, mv, vadd, Q


def transitions(A, x, u, W):
    return {vadd(mv(A, x), u, w) for w in W}


def safe(x):
    return all(-1 <= a <= 1 for a in x)


def direct(A, W, J, V, U, H):
    if type(H) is not int or H < 1:
        raise ValueError('H must be a positive integer')
    def walk(t, x, history):
        if t == H or not safe(x):
            return None
        for u in U:
            src = transitions(A, x, u, W)
            rep = transitions(J, x, u, V)
            for y in sorted(src):
                prefix = history + (u, y)
                if y not in rep:
                    return {'transition': t, 'prefix': prefix,
                            'first_unsafe_successor': not safe(y)}
                witness = walk(t+1, y, prefix)
                if witness is not None:
                    return witness
        return None
    x0 = (Q(0), Q(0))
    witness = walk(0, x0, (x0,))
    return {'accepted': witness is None, 'witness': witness}


def experiment():
    A = mat([[0,1],[0,0]])
    J = mat([[1,1],[0,0]])
    zero = (vec([0,0]),)
    W = zero + (vec([0,1]),)
    U = (vec([0,0]),vec([1,0]))
    M = [(A,zero),(A,W),(J,zero)]
    rows = []
    for H in (1,2):
        for i,j in permutations(range(3),2):
            rows.append(dict(task='ordered',H=H,source=i,representative=j,
                             **direct(*M[i],*M[j],U,H)))
    for H in (1,2):
        V = zero + (vec([2,0]),)
        rows.append(dict(task='exit_sensitive',H=H,source='i',representative='j',
                         **direct(A,V,A,zero,U,H)))
    return rows
