import sys, json
for line in sys.stdin:
    if line.startswith('{'):
        d=json.loads(line); print({k:d[k] for k in ['p','L','best_t','best_E_over_A','n_S1','n_S2','secs']}, flush=True); print('   profile:', d['profile'], flush=True)
    else: print(line.rstrip(), flush=True)
