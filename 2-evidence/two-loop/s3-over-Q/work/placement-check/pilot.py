from independent import *
import sys,time
import json
s=int(sys.argv[1]); count=int(sys.argv[2])
examples=[((),(0,2,4,5,8),(1,3,6,7,9)),((0,),(2,4,5,8),(1,3,6,7,9)),((0,2),(4,5,8),(1,3,6,7,9)),((0,2),(8,1,4,5),(9,3,6,7)),((0,2,8),(1,4,5),(3,6,7,9))]
place=examples[s]
t=time.process_time();out=evaluate(SHAPES[s],place,rows=slice(count))
print(json.dumps(dict(shape=SHAPES[s],rows=count,cpu=time.process_time()-t,first=out[:,0].tolist(),jac=jac(place))),flush=True)

