# how many AlCoCrFeNi compositions on the 1 at.% grid lie exactly on VEC = 6.87 (the reading session counted 12,751 of 3,764,376)
import sys,os,subprocess,json
sys.path.insert(0,os.environ['MAT_SRC'])
from mkquery import *
T=os.path.join(__import__('tempfile').gettempdir(),'mat_ties.txt');B=os.environ['CJ']
for nm,c in (('VEC = 6.87',[('mean','vec',6.87,6.87)]),('VEC <= 6.87',[('mean','vec',None,6.87)]),('all',[])):
    build(T,['Al','Co','Cr','Fe','Ni'],5,100,c);
    for md in ('oracle','join','enum'): r=json.loads(subprocess.run([B,md,T,'1'],capture_output=True,text=True).stdout);print(nm,md,int(r['count']),int(r['library']))
