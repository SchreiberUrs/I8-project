"""Replay Memo 88 or 92 with the same rank and kernel formulas, sorting updated event prices."""
import json, sys, time
from unittest.mock import patch
from price_root_profiles import A, COST, ULTRA, check_stop, read
from refine_portfolio import BothMenus

sys.path[:0] = [str(A), str(ULTRA)]
import physical_gravitino_cut
import four_pencil_allocation as planner
import rank_six_complete_allocation as six
import five_plane_chiral_allocation as five

def run(which, control=False):
    check_stop()
    module, method, stem = {
        "88": (six, six.run, "rank-six-complete-allocation"),
        "92": (five, five.run_ideal, "five-plane-chiral-allocation"),
    }[which]
    start = time.perf_counter()
    menu = BothMenus()
    vals, known = menu.history()
    vals = menu.conservative(vals, known)
    for w,r in menu.family:
        menu.evaluate(w,r,menu.original,True)
    if "--ward" in sys.argv and not control:
        source=next((v for v in ("closinghub","finalhub","laterhub","allhub","midhub","midform","fullform","formpilot","frozen","sector","census","uniform","joint","seeded","marked","restricted","coherent") if "--"+v in sys.argv),None)
        profile=(source+"-ward-profiles" if source else "ward-profile-closure")
        ward=read(COST/(profile+".json"))
        assert ward["known_profiles"]==len(known) and len(ward["effective_prices"])==len(vals)
        assert all(all(a<=b for a,b in zip(u,v)) for u,v in zip(ward["effective_prices"],vals))
        vals=ward["effective_prices"]
    caps = {(w,r): menu.evaluate(w,r,vals)[0] for w,r in menu.family}
    original = read(ULTRA / (stem + ".json"))
    upper=original["upper"];added=[];suffix=""
    if "--nine" in sys.argv and not control:
        from certify_nine_grade_menus import checked_menus
        added=checked_menus(menu,vals)
        for m in added:
            for j,v in enumerate(m["rates"],3):
                if (m["w"],j) in caps:caps[m["w"],j]=min(caps[m["w"],j],v)
        suffix+="-nine"
    if "--upper" in sys.argv and not control:
        u=read(COST/"joint-upper-currents.json")
        assert abs(u["previous"]-upper)<3
        upper=min(upper,u["revised"]);suffix+="-joint-upper"

    if "--ward" in sys.argv and not control:
        suffix+="-ward"
    if "--ward" in sys.argv and not control and source:suffix+="-"+source
    if "--catalog" in sys.argv and not control:
        from hashlib import sha256
        cat=read(COST/("all-menus-"+profile+".json"))
        assert cat["profile_sha256"]==sha256((COST/(profile+".json")).read_bytes()).hexdigest()
        for z in cat["rows"]:
            key=z["w"],z["r"]
            if key in caps:caps[key]=min(caps[key],z["mixed"])
        suffix+="-catalog"
    if "--pair" in sys.argv and not control:
        u=read(COST/"pair-upper-prices.json")
        assert abs(u["previous"]-upper)<3
        upper=u["with_arity_cap"];suffix+="-pair"
    if "--redesign" in sys.argv and not control:
        u=read(COST/"extended-upper-dual-40.json")
        opt=read(COST/"multi-upper-dual-7-24-uniform.json")["variants"][0]
        assert opt["checked"]==376
        mix=read(COST/"mixed-upper-prices.json")["totals"]
        upper=mix["reference"];assert upper<=opt["total"]
        if "--large-waves" in sys.argv:upper=mix["factored"]
    if "--partial" in sys.argv and not control:suffix+="-partial"
    if "--jets" in sys.argv and not control:suffix+="-jets"
    if "--angular" in sys.argv and not control:suffix+="-angular"
    if "--single" in sys.argv and not control:suffix+="-single"
    if "--symplectic" in sys.argv and not control:suffix+="-symplectic"
    if "--horizontal" in sys.argv and not control:suffix+="-horizontal"
    if "--simplex" in sys.argv and not control:suffix+="-simplex"
    result = {}
    native_measure = planner.measure
    def capture(abs_fn, old_fn):
        fetch = planner.load
        def read_with_prices(path):
            check_stop()
            old = fetch(path)
            if path.name != "parity-kernel-allocation-reflected.json":
                return old
            events = []
            for p,n,r,w,t,tag in old["all_stages"]:
                if n == 9 and not t and not control:
                    rate = max(caps[w,k] for k in range(3,r+1))
                    if rate < p:
                        p,tag=rate,"all stationary partitions; " + str(tag)
                events.append([p,n,r,w,t,tag])
            return dict(old, all_stages=sorted(events))
        with patch.object(planner,"load",read_with_prices):
            if "--partial" in sys.argv and not control:
                from partial_shape_allocation import partial_measure
                cap,lower,initial,cells=partial_measure(planner,abs_fn,old_fn,profile,"--jets" in sys.argv,"--angular" in sys.argv,"--single" in sys.argv,"--symplectic" in sys.argv,"--horizontal" in sys.argv,"--simplex" in sys.argv)
            else:cap, lower, initial, cells = native_measure(abs_fn, old_fn)
        assert cap == original["capacity"]
        assert sum(c["spent"] for c in cells) == cap and cells[-1]["residual"] == 0
        assert all(cells[j]["tariff"] <= cells[j+1]["tariff"] for j in range(len(cells)-1))
        if control:
            assert abs(lower-original["lower"]) < 8
        else:
            assert lower <= original["lower"]+8
        result.update(cells=cells, capacity=cap, lower=lower, upper=upper, periods=original["periods"],
                      old_total=original["total"],total=lower+upper+original["periods"])
        return cap,lower,initial,cells
    with patch.object(six,"measure",capture):
        method(False)
    assert result
    result.update(memo=which, control=control, profiles=len(known), additional_profiles=(ward.get("additional_known",0) if "--ward" in sys.argv and not control else 0), new_grade_menus=len(added),
                  elapsed_s=time.perf_counter()-start, cpu_s=time.process_time(),
                  stage_prices=[[w,r,menu.family[w,r][0],v] for (w,r),v in caps.items()])
    if "--redesign" in sys.argv and not control:
        result.update(upper_design="uniform variable counts, shared periods",upper_capacity=opt["nodes"],ordinary_upper_products=opt["active"],
                      mixed_wave_upper=mix["factored"],mixed_wave_capacity=44584,mixed_wave_products=152,
                      mixed_wave_total=result["lower"]+mix["factored"]+result["periods"])
    output=("cycle6-"+source+"-portfolio-"+which if not control else "cycle6-control-"+which)+".json"
    (COST / output).write_text(json.dumps(result,indent=2)+"\n","ascii")
    print(which,control,len(known),result["total"],result["old_total"]-result["total"],result["cpu_s"],flush=True)
if __name__=="__main__":
    run(sys.argv[1],"control" in sys.argv)
