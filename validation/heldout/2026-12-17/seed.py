from pathlib import Path


def pair_seed(seed, x, y):
    h = 14695981039346656037
    for v in f'{seed}\t{x}\t{y}'.encode():
        h = ((h ^ v) * 1099511628211) & 0xffffffffffffffff
    return (h ^ (h >> 32)) & 0x7fffffff


if __name__ == '__main__':
    seeds = set()
    for line in Path('calls').read_text().splitlines():
        a = line.split()
        if '--seed' in a:
            s = a[a.index('--seed')+1]
            for x, y in [('AX','Z'),('Tel','Cancer'),('007','Z'),('7','Z')]:
                seeds.add(f'{s} {x} {y}\t{pair_seed(s,x,y)}\n')
    Path('seeds').write_text(''.join(sorted(seeds)))
