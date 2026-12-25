import os, sys, json, numpy as np
mode, RUN = sys.argv[1], sys.argv[2]; sys.argv = ['split.py', RUN]; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'split.py')).read().split("if __name__ == '__main__':")[0])
if mode == 'tool':
    base = step(5); u = step(5, 'uniform'); U = np.array([.7, -.3]); dsw = u['sw'][0] - u['sw'][1]
    print('T1 uniform: J - U*(dW) = %.1e %.1e (J = %.1e %.1e)' % (*(np.array(u['J']) - U*dsw), *u['J']))
    c = np.array([1e-6, -2e-6]); k = step(5, c)
    print('T2 add constant: dRe - c*M-(1) = %.1e %.1e | dJ - c*dW = %.1e %.1e' % (*(np.array(k['Re']) - base['Re'] - c*base['sw'][1]), *(np.array(k['J']) - base['J'] - c*(base['sw'][0] - base['sw'][1]))))
    print('T3 residuals max |Z^T r| stage %.1e, end %.1e (scale of stage load %.1e)' % tuple(base['res']), '| beta', base['beta'])
else:
    import os
    done = sum(1 for _ in open('n24.jsonl')) if os.path.exists('n24.jsonl') else 0
    with open('n24.jsonl', 'a') as f:
        for n in range(done, 24): f.write(json.dumps(step(n)) + '\n'); f.flush()
    print('done')
