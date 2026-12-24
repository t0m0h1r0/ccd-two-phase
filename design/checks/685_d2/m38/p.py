import json,sys
w=set(map(int,sys.argv[1:]))
for l in open('c685.jsonl'):
    c=json.loads(l)
    if c['id'] in w: print('=====',c['id'],c['created_at']);print(c['body'])
