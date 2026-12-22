"""Triangle factors for the complete 24-vertex (4,5)-Ramsey catalogue.
Python 3.10+. No network or third-party packages. See DATA.md for credit.

python verify_factors.py                # read the certificate and check it
python verify_factors.py --generate OUT # independently search, writing gzip
"""
from pathlib import Path
from itertools import combinations
import gzip
import hashlib
import sys

ROOT = Path(__file__).resolve().parent
SHA = "83ca4028f206b2fa4315ef219b8c2c57c7835209673dd8183d8fb4353bd4fdd0"
SIZE = 352366
N = 24


def need(condition, detail):
    if not condition:
        raise ValueError(detail)


def input_lines():
    with gzip.open(ROOT / "r45_24.g6.gz", "rb") as f:
        data = f.read()
    need(hashlib.sha256(data).hexdigest() == SHA, "catalogue checksum")
    lines = data.splitlines()
    need(len(lines) == SIZE, "catalogue size")
    print("Input SHA-256", SHA, flush=True)
    return lines


def check(lines, cert):
    # Work directly with the graph6 bit for each required edge.
    need(len(cert) == (N+1)*len(lines), "certificate length")
    letters = set(range(65, 65+N))
    for j, g in enumerate(lines):
        need(len(g) == 47 and g[0] == 63+N, j)
        i = (N+1)*j
        order = cert[i:i+N]
        need(cert[i+N] == 10 and set(order) == letters, j)
        for a in range(0, N, 3):
            for x, y in combinations(order[a:a+3], 2):
                u, v = x-65, y-65
                if u > v:
                    u, v = v, u
                e = v*(v-1)//2 + u
                need(((g[1+e//6]-63) >> (5-e%6)) & 1, (j, u, v))
    print("Verified", SIZE, "partitions into eight triangles.")
    print("Checked", SIZE*24, "edge incidences.")
    print("Certificate SHA-256 (uncompressed)", hashlib.sha256(cert).hexdigest())


def generate(lines):
    # This search is separate from the edge-by-edge checker.
    answers = bytearray()
    for index, line in enumerate(lines):
        G = [0]*N
        stream = (bit for value in line[1:] for bit in f"{value-63:06b}")
        for v in range(N):
            for u in range(v):
                if next(stream) == '1':
                    G[v] |= 1 << u
                    G[u] |= 1 << v

        def factor(S):
            if not S:
                return ()
            best, v = N+1, -1
            todo = S
            while todo:
                x = (todo & -todo).bit_length()-1
                d = (G[x] & S).bit_count()
                if d < best:
                    best, v = d, x
                todo &= todo-1
            if best < 2:
                return None
            nbr = G[v] & S
            while nbr:
                u = (nbr & -nbr).bit_length()-1
                nbr &= nbr-1
                last = nbr & G[u]
                while last:
                    w = (last & -last).bit_length()-1
                    last &= last-1
                    a = factor(S ^ (1 << v) ^ (1 << u) ^ (1 << w))
                    if a is not None:
                        return (v, u, w) + a
            return None

        witness = factor((1 << N)-1)
        need(witness is not None, index)
        answers.extend(x+65 for x in witness)
        answers.append(10)
        if (index+1) % 50000 == 0:
            print("Factored", index+1, flush=True)
    return bytes(answers)


if __name__ == "__main__":
    records = input_lines()
    if len(sys.argv) == 1:
        with gzip.open(ROOT / "factors.txt.gz", "rb") as f:
            check(records, f.read())
    elif len(sys.argv) == 3 and sys.argv[1] == "--generate":
        output = generate(records)
        check(records, output)
        with open(sys.argv[2], "xb") as f:
            f.write(gzip.compress(output, compresslevel=7, mtime=0))
    else:
        raise SystemExit("Usage: python verify_factors.py [--generate NEW_FILE.gz]")

