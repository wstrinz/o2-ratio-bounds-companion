"""Solver-free end-to-end proof of both stated full-band O(2) exclusion regions."""
from hashlib import sha256
import json
from ratio_interval import extend
from singlet_interval import HERE, MODEL, Q, prove


WITNESSES = (
    ("shuttle-ope-7_5-d11.json", "48ca74169b2d5ba5fd8dab6ff4f29b7c6e1309af4f7c1c0d7e355a6252b3ed37", "1", "7/5"),
    ("shuttle-ope-11_5-d11.json", "53db26a4688d484ccc8ada2f91722d76a8303cdd0bd923518112059fd8d15076", "11/5", "5/2"),
)


def run():
    model=json.loads((MODEL/"fixed-point.json").read_bytes())
    assert model["external_dimensions"]["p"]=="32443/62500"
    assert model["external_dimensions"]["t"]=="123629/100000"
    assert model["scalar_lower_bounds_after_isolated"]=={"0+":"3","1":"3","2+":"3","3":"1","4":"3"}
    assert set(model["operator_basis"])=={"0+","0-","1","2+","2-","3","4"}
    lo,hi=Q(5059,3353),Q(1267,839)
    radius=Q(1,10**7)
    receipts=[]
    for name,digest,ratio_lo,ratio_hi in WITNESSES:
        path=HERE/name
        assert sha256(path.read_bytes()).hexdigest()==digest
        result=prove(path,(hi+lo)/2,(hi-lo)/2,radius,direct=True)
        assert result["s"]==[str(lo),str(hi)] and result["ratio_center"][:3]==["121/100","1","91/50"]
        assert result["matrix_controls"]==9*6*12*12
        extension=extend(result)
        assert any(Q(cell["lo"])<=Q(ratio_lo) and Q(cell["hi"])>=Q(ratio_hi)
                   for cell in extension["ratio_intervals"])
        receipts.append(dict(spectrum=result,ope_extension=extension))
        print("Verified",name,result["s"],extension["ratio_intervals"],flush=True)
    out=dict(model_sha256=sha256((MODEL/"fixed-point.json").read_bytes()).hexdigest(),
             exterior_centers={"p":"32443/62500","t":"123629/100000","sss/pps":"121/100","tts/pps":"91/50"},
             closed_coordinate_radius=str(radius),scalar_gaps=model["scalar_lower_bounds_after_isolated"],
             spanning_unitary_spins=True,certificates=receipts)
    (HERE/"shuttle-proof.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    run()
