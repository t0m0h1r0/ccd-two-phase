import json, os, hashlib, glob, numpy as np, pickle, sys
sys.path.insert(0, os.environ['STEPDIR']); from curve import evalz
A = os.path.dirname(os.environ['OLDRUN']); W = os.environ['STEPDIR']
for v in ('dense', 'sparse'):
    L = [json.loads(l) for l in open(A + '/' + v + '/log')]; h = L[0]['head']; bad = [f for f, s in h['sha256'].items() if not os.path.exists(W + '/' + f) or hashlib.sha256(open(W + '/' + f, 'rb').read()).hexdigest() != s]
    print(v, 'build', h['build'], h['stop'], 'N', h['N'], 'M', h['M'], 'done', L[-1].get('done'), 'gate lines', sum(1 for l in open(A + '/' + v + '/gate.jsonl') if l.strip()), '| files differing from PR head', bad)
R = [[json.loads(l)['rec'] for l in open(A + '/' + v + '/log') if '"rec"' in l] for v in ('dense', 'sparse')]
print('L4 iterations within +-1:', all(abs(a['its'] - b['its']) <= 1 and all(abs(x - y) <= 1 for x, y in zip(a['map_its'], b['map_its'])) for a, b in zip(R[0][1:], R[1][1:])))
# control: the loose Newton stop must be seen by the one-step line
M = pickle.load(open('l4_old.pkl', 'rb'))[0]
a, b = [np.load(A + '/ctl_%s/s_001.npz' % k) for k in ('tight', 'loose')]; s = np.arange(0, 32, 1/64)
print('control (N=48): |dy|/|y| %.2e, max|dc|/R %.2e (lines 1e-12, 1e-13)' % (np.linalg.norm(a['y1'] - b['y1'])/np.linalg.norm(a['y1']), np.abs(evalz(a['c1'], s) - evalz(b['c1'], s)).max()/.26))
