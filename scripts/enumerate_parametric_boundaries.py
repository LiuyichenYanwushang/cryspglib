#!/usr/bin/env python3
"""Exact affine collision and named-incidence witnesses for packed PIR pairs.

The output is geometry plus representative runtime queries, not a proof of
character correctness on all lift sheets. Each slot retains its native index.
"""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, floor, gcd, lcm
from pathlib import Path

from enumerate_finite_target_keys import E, cube_vertices, dot, flat, inv, load_frames, mat, sub, vec

SOURCE_SHA = 'cf5e98c3c79ccdd56a25232b916efdee378791b52d6ae5712aa082c3e0d99ac3'


def qvec(xs):
    return tuple(F(*x) for x in xs)


def read_geometry(path):
    embeddings = defaultdict(dict)
    named = defaultdict(set)
    with gzip.open(path, 'rt', encoding='ascii') as f:
        for line in f:
            # Single-threaded libtest prefixes the first printed row with
            # "test <path> ... "; the remaining rows start at column zero.
            if line.startswith('test ') and ' ... ' in line:
                line = line.split(' ... ', 1)[1]
            tag, *row = line.rstrip('\n').split('\t')
            if tag == 'E':
                sg, child, ordinal = map(int, row[:3])
                a, b, c, d, e, g, h, i, j = map(F, row[3:])
                if ordinal in embeddings[sg]:
                    raise ValueError(f'duplicate embedding {ordinal}')
                embeddings[sg][ordinal] = (child, ((a,b,c),(d,e,g),(h,i,j)))
            elif tag == 'C':
                sg, a, b, c = row
                named[int(sg)].add((F(a), F(b), F(c)))
            elif tag in ('E_ERR', 'C_ERR'):
                raise ValueError(line.rstrip())
    ordinals = sorted(i for es in embeddings.values() for i in es)
    if (set(named) != set(embeddings) or len(named) != 230
        or ordinals != list(range(15239))):
        raise ValueError('geometry export lacks a full ordinary frame census')
    return embeddings, named


def region(raw, parent_basis):
    arms = tuple(tuple(qvec(a[k]) for k in ('offset','alpha','beta','gamma')) for a in raw['arms'])
    width = raw['dimension'] // (2*len(arms))
    if width < 1 or width*2*len(arms) != raw['dimension']:
        raise ValueError('invalid signed source arm width')
    rows = [r for a in arms for r in zip(*(vec(parent_basis,v) for v in a[1:]))]
    for op in raw['operations']:
        tau, rho = qvec(op['tau']), qvec(op['irtranslation'])
        for a, trace in zip(arms,op['traces'],strict=True):
            if any(x for c in trace for x in c):
                if any(dot(v,sub(rho,tau)) for v in a[1:]):
                    raise ValueError('nonzero residual native character slope')
                rows.append(tuple(dot(rho,v) for v in a[1:]))
    periods = []
    for column in zip(*rows):
        d = lcm(*(v.denominator for v in column))
        g = gcd(*(int(v*d) for v in column))
        periods.append(F(d,g) if g else F(0))
    if sum(bool(x) for x in periods) != raw['rank']:
        raise ValueError('native slots do not match archived parameter rank')
    cells = tuple(E[i]+(0,) for i,p in enumerate(periods) if not p)
    # Each arm is offset followed by three slopes in unit-box coordinates.
    normalized = [(a[0],*(tuple(p*x for x in v) for p,v in zip(periods,a[1:]))) for a in arms]
    signed = tuple(v for a in normalized for v in (a,tuple(tuple(-x for x in u) for u in a)))
    return tuple(periods), cells, signed, width


def linear(A, arms):
    return tuple(tuple(vec(A,v) for v in a) for a in arms)


def diff(a,b):
    return tuple(sub(x,y) for x,y in zip(a,b))


def reduce(u):
    return tuple(x % 1 for x in u)


def evaluate(a,u):
    return tuple(dot(row,(1,*u)) for row in zip(*a))


def permutations(arms, ops):
    # Coordinates here are primitive-dual. The offset may change by an
    # integer vector; slopes must match literally. Preserve duplicate arms.
    signatures = defaultdict(list)
    signature = lambda a: (reduce(a[0]), *a[1:])
    for i,a in enumerate(arms):
        signatures[signature(a)].append(i)
    for R,_ in ops:
        image = defaultdict(list)
        for i,a in enumerate(linear(tuple(zip(*inv(R))),arms)):
            image[signature(a)].append(i)
        if image.keys() != signatures.keys() or any(len(v)!=len(signatures[k]) for k,v in image.items()):
            raise ValueError('no affine slot action modulo primitive reciprocal lattice')
        perm = [None]*len(arms)
        for key,indices in image.items():
            for i,j in zip(indices,signatures[key]):
                perm[i]=j
        yield tuple(perm)


@lru_cache(maxsize=8192)
def event_flats(affine, box):
    m = []
    for offset, *row in zip(*affine):
        m.append(range(ceil(offset+sum(min(0,x) for x in row)),
                       floor(offset+sum(max(0,x) for x in row))+1))
    ans = set()
    for rhs in product(*m):
        g = flat(box+tuple(tuple(row)+(i-offset,) for (offset,*row),i in zip(zip(*affine),rhs)))
        if g is not None and len(g)>len(box) and cube_vertices(g):
            ans.add(g)
    return ans


def closure(events, box):
    events = sorted(events)
    flats = [box]
    seen = {box}
    # Pair proper flats only; fixed points need no successors.
    for f in flats:
        if len(f)==3:
            continue
        for e in events:
            g=flat(f+e)
            if g is not None and len(g)>len(f) and g not in seen and cube_vertices(g):
                flats.append(g)
                seen.add(g)
    return flats


def on(f,u):
    return all(dot(r[:3],u)==r[3] for r in f)


def witness(f, events):
    vertices = cube_vertices(f)
    bad = []
    for g in events:
        if not all(on(g,u) for u in vertices):
            bad.append(g)
        elif not all(row in f for row in g) and flat(f+g)!=f:
            # Clipping can force an event that does not contain the affine
            # flat itself (e.g. x+y=0 in the nonnegative quadrant). Only the
            # stricter intersection has a realizable maximal-hit signature.
            return None
    if len(vertices)==1:
        return vertices[0]
    # Each bad flat forbids at most len(vertices)-1 positive integer weights t.
    for t in range(1,len(bad)*(len(vertices)-1)+2):
        w = [t**i for i in range(len(vertices))]
        u = tuple(dot(v,w)/sum(w) for v in zip(*vertices))
        if not any(on(g,u) for g in bad):
            return u
    raise ValueError('witness escape bound violated')


def fibers(points):
    result = defaultdict(list)
    for i,p in enumerate(points):
        result[p].append(i)
    return sorted(map(tuple,result.values()))


def star_signature(points, perms, names):
    groups = {g[0]:g for g in fibers(points)}
    owner = {i:j for j,g in groups.items() for i in g}
    out=[]
    while groups:
        j = min(groups)
        orbit = sorted({owner[perm[j]] for perm in perms})
        littles = sum(owner[perm[j]] == j for perm in perms)
        star = [groups.pop(i) for i in orbit]
        if littles*len(star) != len(perms) or len(set(map(len,star)))!=1:
            raise ValueError('bad folded star or slot dimension')
        named = any(points[i] in names for i in orbit)
        out.append(('N' if named else 'U')+str(littles)+':' + '+'.join(','.join(map(str, g)) for g in star))
    return ';'.join(out)


def geometry_witnesses_iter(box, parent, child, names, perms):
    # Simultaneous exact coincidences preserve integer winding values. For
    # rotation events the checked affine permutations supply the missing
    # constant winding; no per-rotation pair product is needed.
    form = {diff(a,b) for arms in (parent,child) for a,b in combinations(arms,2)}
    form.update((sub(a[0],k),*a[1:]) for a in child for k in names)
    events = {f for a in form for f in event_flats(a,box)}
    for f in closure(events,box):
        u = witness(f,events)
        if u is None:
            continue
        p = [reduce(evaluate(a,u)) for a in parent]
        q = [reduce(evaluate(a,u)) for a in child]
        yield u, len(f)-len(box), '+'.join(','.join(map(str,g)) for g in fibers(p)), star_signature(q,perms,names)

# Materialize per cached key, never cache a consumed iterator.
@lru_cache(maxsize=256)
def geometry_witnesses(*args):
    return tuple(geometry_witnesses_iter(*args))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sources', type=Path, help='pinned gzip JSON archive projection')
    p.add_argument('geometry', type=Path, help='gzip receipt of the Rust geometry exporter')
    p.add_argument('groups', nargs='+', type=int)
    p.add_argument('--output', type=Path, required=True, help='new gzip witness TSV')
    args = p.parse_args()
    data = gzip.decompress(args.sources.read_bytes())
    if sha256(data).hexdigest() != SOURCE_SHA:
        p.error('unexpected source projection bytes')
    embeddings, named = read_geometry(args.geometry)
    frames = load_frames()
    basis = {sg: inv(f[1]) for sg,f in frames.items()}
    names = {sg: frozenset(reduce(vec(basis[sg], v)) for v in ps) for sg,ps in named.items()}
    counts = defaultdict(lambda: [0,0,0,0,0,0])
    records = [r for r in json.loads(data)['records'] if r['spacegroup'] in args.groups]
    if {r['spacegroup'] for r in records} != set(args.groups):
        p.error('requested SG has no packet records')
    with args.output.open('xb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as out:
        out.write(b'parent_sg\tpir\tordinal\tchild_sg\talpha\tbeta\tgamma\tcodim\tparent_fibers\tchild_stars\n')
        for source in records:
            sg,pir = source['spacegroup'],source['irnumber']
            period, box, signed, width = region(source,basis[sg])
            parent = linear(basis[sg],signed)
            tuple(permutations(parent,frames[sg][2]))
            summary = counts[sg]
            summary[0] += 1
            for ordinal,(child,Tt) in sorted(embeddings[sg].items()):
                q = linear(mat(basis[child],Tt),signed)
                perms = tuple(permutations(q,frames[child][2]))
                summary[1] += 1
                for u,rank,pf,stars in geometry_witnesses(box,parent,q,names[child],perms):
                    point = [x*y for x,y in zip(period,u)]
                    row = [sg,pir,ordinal,child,*point,rank,pf,stars]
                    out.write(('\t'.join(map(str,row))+'\n').encode('ascii'))
                    summary[2+rank] += 1
            print('period',sg,pir,*period,'width',width)
    for sg,c in sorted(counts.items()):
        print('summary',sg,*c)


if __name__ == '__main__':
    main()
