from A0012_conditional_split import *
def run():
    paths=json.loads((TRACK/'work/A0012-selected-split.json').read_bytes())['nonzero']
    checks=[];t=perf_counter()
    for path,lower in paths:
        z=sample(tuple(path),((1,2),(2,),(1,2,1,2,1,2,1,3,2,1,2)))
        checks.append(dict(path=path,selected_rank_residue=lower,**z))
    print(json.dumps(dict(handles=checks,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':run()

