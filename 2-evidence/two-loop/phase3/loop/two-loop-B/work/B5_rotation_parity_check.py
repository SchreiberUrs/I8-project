import inspect
import B5_rotation_survey as S
def main():
    scope=dict(vars(S))
    src=inspect.getsource(S.run).replace('B=E.higher(z)','ref=E.reflect(z);B={i:(z.get(i,0)-ref.get(i,0))%E.P for i in z.keys()|ref.keys() if (z.get(i,0)-ref.get(i,0))%E.P}')
    exec(src,scope)
    scope['run']()
    scope['run']((2,2,0),'square')
if __name__=='__main__':main()
