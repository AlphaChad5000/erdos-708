import random
from exhaustive import kuhn, hall_violator
random.seed(1)
agree = 0; nfail = 0
for trial in range(20000):
    n = random.randint(1, 8); w = random.randint(1, 9)
    masks = [0]*n
    for i in range(n):
        for j in range(w):
            if random.random() < random.choice([0.15, 0.3, 0.5]):
                masks[i] |= 1 << j
    a = kuhn(masks); b = hall_violator(masks) is None
    assert a == b, (masks, a, b)
    agree += 1; nfail += (not a)
print("kuhn vs brute-force Hall agree on", agree, "random graphs;", nfail, "had no saturating matching")
