#!/usr/bin/env python3
"""Enumerate the finite lookup keys on all 230 strict child reciprocal tori.

For primitive reciprocal coordinates u, a rotation K fixes u exactly modulo
lattice on a flat (K−I)u=m. On any set with the same active events and their
integer windings, the finite multiplier is constant. This enumerates event
intersection flats, not connected components; a rational witness per clipped
flat minus its proper subflats suffices. No floating arithmetic or k-grid.
"""

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
Z = (0, 0, 0)
# Rows of parent_primitive_basis in the strict Hall frame, scaled by six.
BASIS = {
    'P': ((6, 0, 0), (0, 6, 0), (0, 0, 6)),
    'A': ((0, 3, 3), (0, -3, 3), (6, 0, 0)),
    'B': ((3, 0, 3), (-3, 0, 3), (0, 6, 0)),
    'C': ((3, 3, 0), (-3, 3, 0), (0, 0, 6)),
    'I': ((-3, 3, 3), (3, -3, 3), (3, 3, -3)),
    'F': ((0, 3, 3), (3, 0, 3), (3, 3, 0)),
    'R': ((4, 2, 2), (-2, 2, 2), (-2, -4, 2)),
}


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def vec(A, u):
    return tuple(dot(a, u) for a in A)


def mat(A, B):
    return tuple(tuple(dot(a, b) for b in zip(*B)) for a in A)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def inv(A):
    def cross(a, b):
        return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
    cols = tuple(cross(A[i-2], A[i-1]) for i in range(3))
    d = dot(A[0], cols[0])
    return tuple(tuple(F(x)/d for x in row) for row in zip(*cols))


def integer(x):
    if x.denominator != 1:
        raise ValueError(f'not a lattice integer: {x}')
    return int(x)


def load_frames():
    side = json.loads((ROOT/'scripts/data/iso_irrep_data_hall_v1.json').read_text())
    if side['frame_semantics'] != 'direct-source-frame-P=I-p=0':
        raise ValueError('unexpected Hall data frame')
    raw = (ROOT/side['inputs']['spglib_artifact']['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest() != side['inputs']['spglib_artifact']['sha256']:
        raise ValueError('Hall artefact digest mismatch')
    prov = json.loads(raw)
    spg = prov['spg']
    # Bind the provenance operations and index to today's shipped database, not
    # just to an earlier successful SHA of the upstream fixture.
    generated = (ROOT/'src/irrep/generated_data.rs').read_text()
    rust = (ROOT/'src/spg_database.rs').read_text()

    def packed(text, name):
        m = re.search(r'pub static '+name+r':[^=]*= \[\n(.*?)\n\];', text, re.S)
        return list(map(int, re.findall(r'\d+', re.sub(r'//[^\n]*', '', m[1]))))

    selected = packed(generated, 'SG_DATA_HALL')
    if (len(selected) != 231 or prov['translation_denominator'] != 12
        or packed(rust, 'SYMMETRY_OPERATIONS') != spg['symmetry_operations']
        or packed(rust, 'SYMMETRY_OPERATION_INDEX') != [x for row in spg['symmetry_operation_index'] for x in row]):
        raise ValueError('Rust Hall data and provenance differ')
    frames = {}
    for frame in side['spacegroups']:
        sg, hall = frame['spacegroup'], frame['data_hall']
        if hall != selected[sg] or spg['spacegroup_number'][hall] != sg or sg in frames:
            raise ValueError(f'inconsistent strict Hall identity: {sg}/{hall}')
        n, start = spg['symmetry_operation_index'][hall]
        D = tuple(tuple(F(x,6) for x in row) for row in BASIS[frame['centering']])
        B = tuple(zip(*D))
        Bi = inv(B)
        reps = {}
        for code in spg['symmetry_operations'][start:start+n]:
            t, r = divmod(code,3**9)
            entries = tuple((r//3**i)%3 -1 for i in reversed(range(9)))
            R = tuple(entries[i:i+3] for i in range(0,9,3))
            tr = tuple(F((t//12**i)%12,12) for i in (2,1,0))
            P = tuple(tuple(integer(c) for c in row) for row in mat(mat(Bi,R),B))
            p = vec(Bi,tr)
            if P in reps:
                tuple(map(integer, sub(p,reps[P])))
            else:
                reps[P] = p
        if len(reps) != frame['source_operation_count'] or reps.get(E) != Z:
            raise ValueError(f'incomplete primitive quotient: {sg}/{hall}')
        ops=list(reps.items())
        i=next(i for i,(R,_) in enumerate(ops) if R==E)
        ops[0],ops[i]=ops[i],ops[0]  # same strict ordering as little_co_group
        frames[sg] = (hall, inv(D), tuple(ops))
    if sorted(frames) != list(range(1,231)):
        raise ValueError('incomplete strict Hall census')
    return frames


def flat(rows):
    """Exact reduced row echelon form of three coordinates plus RHS."""
    rows=[list(map(F,row)) for row in rows]
    j=0
    for c in range(3):
        i=next((i for i in range(j,len(rows)) if rows[i][c]),None)
        if i is None:
            continue
        rows[i],rows[j]=rows[j],rows[i]
        d=rows[j][c]
        rows[j]=[x/d for x in rows[j]]
        for i,row in enumerate(rows):
            a=row[c]
            if i!=j and a:
                rows[i]=[x-a*y for x,y in zip(row,rows[j])]
        j+=1
    if any(row[3] for row in rows[j:]):
        return None
    return tuple(map(tuple,rows[:j]))


@lru_cache(maxsize=None)
def cube_vertices(A):
    out=set()
    # An extreme point has three independent linear constraints, with the
    # missing constraints chosen from coordinate faces of the closed cube.
    for fixed in combinations(range(3),3-len(A)):
        for bits in product((0,1),repeat=len(fixed)):
            p=flat(A+tuple(E[i]+(b,) for i,b in zip(fixed,bits)))
            if p is not None and len(p)==3:
                u=tuple(row[3] for row in p)
                if all(0<=x<=1 for x in u):
                    out.add(u)
    points=tuple(sorted(out))
    if not points or any(all(u[i]==1 for u in points) for i in range(3)):
        return ()  # empty in the half-open fundamental cell
    return points


def difference(R):
    K=tuple(zip(*inv(R)))
    return tuple(tuple(integer(x) for x in sub(a,b)) for a,b in zip(K,E))


def base_flats(differences):
    ans=set()
    for A in set(differences)-{(Z,Z,Z)}:
        # Closed-cube linear extrema give inclusive exact integer bounds.
        winding=[range(sum(min(0,x) for x in row),1+sum(max(0,x) for x in row)) for row in A]
        for m in product(*winding):
            f=flat(tuple(row+(b,) for row,b in zip(A,m)))
            if f and cube_vertices(f):
                ans.add(f)
    return tuple(sorted(ans))


@lru_cache(maxsize=None)
def strata(differences):
    events=base_flats(differences)
    queue=[()]
    seen={()}
    for f in queue:
        if len(f)==3:
            continue
        for event in events:
            g=flat(f+event)
            if g is not None and len(g)>len(f) and g not in seen and cube_vertices(g):
                seen.add(g)
                queue.append(g)
    return tuple(queue)


def active(differences,u):
    return tuple((i,m) for i,A in enumerate(differences)
                 for m in (vec(A,u),) if all(x.denominator==1 for x in m))


def witness(differences, f):
    vv=cube_vertices(f)
    contained=tuple((i,m) for i,m in active(differences,vv[0])
                    if all(vec(differences[i],u)==m for u in vv[1:]))
    if len(vv)==1:
        return vv[0],contained
    # Positive weights ensure relative interior of the clipped polytope, not
    # necessarily of f. A noncontaining event forbids at most V−1 integer t:
    # one of its row equations gives a nonzero polynomial in t.
    limit=len(base_flats(differences))*(len(vv)-1)+1
    for t in range(1,limit+1):
        weights=[t**j for j in range(len(vv))]
        u=tuple(dot(w,weights)/sum(weights) for w in zip(*vv))
        if active(differences,u)==contained:
            return u,contained
    raise ValueError('relative-interior escape bound violated')


def products(ops):
    index={R:i for i,(R,_) in enumerate(ops)}
    rows=[]
    for R,t in ops:
        row=[]
        for S,s in ops:
            i=index[mat(R,S)]
            delta=sub(tuple(x+y for x,y in zip(t,vec(R,s))),ops[i][1])
            row.append((i,tuple(map(integer,delta))))
        rows.append(tuple(row))
    return rows


def key_for(table, stabilizer):
    indices={i:j for j,(i,_) in enumerate(stabilizer)}
    if not indices or indices.get(0)!=0:
        raise ValueError('missing identity')
    w=tuple(-int(sum(d)) for d in zip(*(m for _,m in stabilizer)))
    n=len(indices)
    return bytes(x for i in indices for j in indices
                 for k,d in (table[i][j],) for x in (indices[k],dot(w,d)%n))


def generate(frames, groups):
    keys={}
    domains=[]
    for sg in groups:
        hall,L,ops=frames[sg]
        diffs=tuple(difference(R) for R,_ in ops)
        table=products(ops)
        group={}
        counts=Counter()
        for f in strata(diffs):
            u,stabilizer=witness(diffs,f)
            key=key_for(table,stabilizer)
            id=hashlib.sha256(key).hexdigest()
            if keys.setdefault(id,key.hex())!=key.hex():
                raise ValueError('signature hash collision')
            q=vec(L,u)
            group.setdefault(id, [[x.numerator,x.denominator] for x in q])
            counts[len(f)]+=1
        domains.append(dict(sg=sg,hall=hall,ranks=[counts[i] for i in range(4)],witnesses=group))
    return dict(schema=1,keys=keys,domains=domains)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('spacegroups',nargs='*',type=int)
    out=p.add_mutually_exclusive_group(required=True)
    out.add_argument('--output',type=Path)
    out.add_argument('--verify',type=Path)
    a=p.parse_args()
    values=generate(load_frames(), sorted(set(a.spacegroups)) or range(1,231))
    data=(json.dumps(values,sort_keys=True,separators=(',',':'))+'\n').encode('ascii')
    if a.output:
        with a.output.open('xb') as raw, gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0) as f:
            f.write(data)
    else:
        with gzip.open(a.verify,'rb') as f:
            if f.read()!=data:
                p.error('key census bytes differ')
    print(len(values['domains']),'frames;',len(values['keys']),'keys;',
          sum(sum(d['ranks']) for d in values['domains']),'flats;', hashlib.sha256(data).hexdigest())


if __name__=='__main__':
    main()
