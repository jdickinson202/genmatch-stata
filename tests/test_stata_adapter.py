"""Contract tests of the adapter with a mock SFI, not a real Stata runtime."""
from pathlib import Path
import sys
import types
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import gm_stata


class FakeTable:
    def __init__(self, values=None):
        self.values = values or {}
    def getObsTotal(self):
        return len(next(iter(self.values.values()))) if self.values else 0
    def get(self, var=None, obs=None, selectvar=None, **kwargs):
        names = list(self.values) if var is None else ([var] if isinstance(var,str) else var)
        ix = range(self.getObsTotal()) if obs is None else ([obs] if isinstance(obs,int) else obs)
        return [[self.values[v][i] for v in names] for i in ix
                if selectvar is None or self.values[selectvar][i]]
    def addVarDouble(self, name):
        self.values[name] = [np.nan]*self.getObsTotal()
    def addVarStrL(self, name):
        self.values[name] = [""]*self.getObsTotal()
    def setObsTotal(self,n):
        for v in self.values:
            self.values[v] = (self.values[v]+[np.nan]*n)[:n]
    def store(self, var, obs, val):
        ix=list(range(self.getObsTotal())) if obs is None else obs
        for i,row in zip(ix,val):
            for v,value in zip(var,row): self.values[v][i]=value
    def storeAt(self,var,obs,val): self.values[var][obs]=val
    def getAt(self,var,obs): return self.values[var][obs]
    def setVarLabel(self,*args): pass
    def dropVar(self,var): del self.values[var]


class AdapterTests(unittest.TestCase):
    def setUp(self):
        self.macros = dict(gm_action="match",varlist="x",balance="x",treatment="tr",touse="use",
                           exact="",caliper="",estimand="ATT",m="1",noreplacement="",noties="",
                           noks="",unpaired="",objective="pvals",loss="lexical",popsize="4",
                           generations="2",wait="1",seed="42",minweight="0",maxweight="1000",
                           mutation=".2",dtolerance=".00001",weights="W",starting="",nolog="nolog",
                           outcome="y",pairs="p",generate="usage",gm_wmat="ow",gm_bmat="ob",
                           gm_fmat="of",gm_hmat="oh",gm_cmat="oc")
        self.data=FakeTable(dict(x=[0.,2.,4.,.1,2.1,4.1,99.],tr=[1,1,1,0,0,0,0],
                                 use=[1,1,1,1,1,1,0],y=[3.,5.,7.,0.,2.,4.,np.nan]))
        self.frames,self.matrices={},dict(W=[[1.]])
        outer=self
        class Frame:
            @staticmethod
            def create(name):
                if name in outer.frames: raise ValueError("frame already exists")
                f=FakeTable()
                f.drop=lambda: outer.frames.pop(name)
                outer.frames[name]=f
                return f
            @staticmethod
            def connect(name): return outer.frames[name]
        class Matrix:
            @staticmethod
            def get(name): return outer.matrices[name]
            @staticmethod
            def store(name,val): outer.matrices[name]=val
        class Macro:
            @staticmethod
            def getLocal(name): return outer.macros.get(name,"")
            @staticmethod
            def setLocal(name,val): outer.macros[name]=val
        sfi=types.ModuleType("sfi")
        sfi.Data,sfi.Frame,sfi.Matrix,sfi.Macro=self.data,Frame,Matrix,Macro
        sfi.SFIToolkit=types.SimpleNamespace(display=lambda message: None)
        sfi.Missing=types.SimpleNamespace(getValue=lambda: 8.988e307)
        self.old=sys.modules.get("sfi")
        sys.modules["sfi"]=sfi

    def tearDown(self):
        if self.old is None: sys.modules.pop("sfi",None)
        else: sys.modules["sfi"]=self.old

    def test_fixed_match_returns_and_original_row_numbers(self):
        gm_stata.run()
        self.assertEqual(float(self.macros["gm_effect"]),3)
        self.assertEqual(self.macros["gm_n"],"6")
        self.assertEqual(self.frames["p"].values["control_obs"],[4.,5.,6.])
        self.assertEqual(self.frames["p"].values["treated_obs"],[1.,2.,3.])
        self.assertEqual(self.data.values["usage"],[1.,1.,1.,1.,1.,1.,0.])

    def test_noncontiguous_sample_mapping(self):
        self.data.values["use"]=[1,0,1,1,0,1,0]
        gm_stata.run()
        self.assertEqual(self.frames["p"].values["treated_obs"],[1.,3.])
        self.assertEqual(self.frames["p"].values["control_obs"],[4.,6.])

    def test_balance_round_trip_and_new_covariate(self):
        gm_stata.run()
        original=np.array(self.matrices["ob"])
        self.macros.update(gm_action="balance",varlist="x")
        gm_stata.run()
        np.testing.assert_array_equal(original,np.array(self.matrices["ob"]))
        self.data.values["x2"]=[v*v for v in self.data.values["x"]]
        self.macros["varlist"]="x x2"
        gm_stata.run()
        self.assertEqual(len(self.matrices["ob"]),2)

    def test_modified_data_rejected(self):
        gm_stata.run()
        self.data.values["x"][0]=1
        self.macros.update(gm_action="balance",varlist="x")
        with self.assertRaisesRegex(ValueError,"changed"):
            gm_stata.run()

    def test_reordered_data_rejected(self):
        gm_stata.run()
        for v in self.data.values: self.data.values[v]=self.data.values[v][::-1]
        self.macros.update(gm_action="balance",varlist="x")
        with self.assertRaisesRegex(ValueError,"changed"):
            gm_stata.run()

    def test_outcome_changes_do_not_change_design_signature(self):
        gm_stata.run()
        self.data.values["y"][0]=99
        self.macros.update(gm_action="balance",varlist="x")
        gm_stata.run()

    def test_outcome_missing_fails_before_creating_outputs(self):
        self.data.values["y"][0]=np.nan
        with self.assertRaisesRegex(ValueError,"outcome"):
            gm_stata.run()
        self.assertFalse(self.frames)
        self.assertNotIn("usage",self.data.values)

    def test_wrong_treatment_rejected(self):
        gm_stata.run()
        self.data.values["tr2"]=self.data.values["tr"].copy()
        self.macros.update(gm_action="balance",varlist="x",treatment="tr2")
        with self.assertRaisesRegex(ValueError,"treatment"):
            gm_stata.run()

    def test_new_balance_missing_rejected(self):
        gm_stata.run()
        self.data.values["new"]=[0.,np.nan,2.,3.,4.,5.,6.]
        self.macros.update(gm_action="balance",varlist="new")
        with self.assertRaisesRegex(ValueError,"missing"):
            gm_stata.run()

    def test_wrong_matrix_rejected(self):
        self.matrices["W"]=[[1.,2.]]
        with self.assertRaisesRegex(ValueError,"dimensions"):
            gm_stata.run()

    def test_optimizer_adapter(self):
        self.macros["weights"]=""
        gm_stata.run()
        self.assertTrue(int(self.macros["gm_eval"])>=4)
        self.assertIn("p",self.frames)

    def test_frame_write_failure_rolls_back(self):
        old=FakeTable.storeAt
        def fail(*args): raise ValueError("write failure")
        FakeTable.storeAt=fail
        try:
            with self.assertRaisesRegex(ValueError,"write failure"):
                gm_stata.run()
            self.assertFalse(self.frames)
            self.assertNotIn("usage",self.data.values)
        finally:
            FakeTable.storeAt=old

    def test_script_entry_point(self):
        import runpy
        runpy.run_path(str(Path(gm_stata.__file__)),run_name="__main__")
        self.assertIn("p",self.frames)

    def test_stata_script_without_dunder_file(self):
        path = Path(gm_stata.__file__)
        self.macros["gm_script"] = str(path)
        exec(compile(path.read_text(), str(path), "exec"), {"__name__": "__main__"})
        self.assertIn("p", self.frames)


if __name__ == "__main__": unittest.main()
