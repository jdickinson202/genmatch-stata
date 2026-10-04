import json
import uuid
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
import gm_stata
import test_stata_adapter
from test_stata_adapter import FakeTable


class GPAdapterTests(unittest.TestCase):
    def setUp(self):
        test_stata_adapter.AdapterTests.setUp(self)
        rng=np.random.default_rng(121)
        x=rng.normal(size=(36,2))
        self.data.values=dict(x=x[:,0].tolist(),x2=x[:,1].tolist(),
                              square=(x[:,0]**2).tolist(),interact=(x[:,0]*x[:,1]).tolist(),
                              tr=([1]*18+[0]*18),use=[1]*36,y=list(np.arange(36.)))
        self.macros.update(varlist="x x2",balance="x x2 square interact",weights="",
                           optimizer="gp",objective="smd",popsize="8",generations="3",wait="3",seed="14",
                           gpfeatures="2",gpdepth="3",gppenalty=".001",gpprefix="learn_",
                           gm_smat="scale",gm_gmat="selection")

    def tearDown(self): test_stata_adapter.AdapterTests.tearDown(self)

    def test_materialized_features_metadata_and_balance(self):
        gm_stata.run()
        names=self.macros["gm_gp_features"].split()
        self.assertTrue(names)
        self.assertEqual(self.macros["gm_covariates"].split(),["x","x2"]+names)
        self.assertEqual(len(self.matrices["ow"]),2+len(names))
        meta=json.loads(self.frames["p"].values["_gm_gp"][0])
        self.assertEqual(meta["features"],names)
        self.assertEqual(len(self.matrices["scale"]),2)
        before=np.asarray(self.matrices["ob"])
        self.macros.update(gm_action="balance",varlist="x x2 square interact")
        gm_stata.run()
        np.testing.assert_allclose(before,self.matrices["ob"])
        self.data.values[names[0]][0]+=1
        with self.assertRaisesRegex(ValueError,"changed since matching"): gm_stata.run()

    def test_noncontiguous_sample_and_zero_feature_result(self):
        self.data.values["use"][0]=0
        self.data.values["use"][3]=0
        self.macros["gppenalty"]="100"
        gm_stata.run()
        self.assertEqual(self.macros["gm_gp_features"],"")
        self.assertEqual(self.macros["gm_covariates"],"x x2")
        self.assertEqual(self.macros["gm_gp_nodes"],"0")
        self.assertNotIn(1.,self.frames["p"].values["treated_obs"])
        self.assertNotIn(4.,self.frames["p"].values["treated_obs"])

    def test_missing_outcome_leaves_no_features_or_frame(self):
        self.data.values["y"][0]=np.nan
        with self.assertRaises(ValueError): gm_stata.run()
        self.assertEqual(self.frames,{})
        self.assertFalse(any(v.startswith("learn_") for v in self.data.values))

    def test_failure_rolls_back_features_and_frame(self):
        original=FakeTable.storeAt
        def fail(table,name,index,value):
            if name=="_gm_gp": raise RuntimeError("metadata failure")
            return original(table,name,index,value)
        with patch.object(FakeTable,"storeAt",fail):
            with self.assertRaisesRegex(RuntimeError,"metadata failure"): gm_stata.run()
        self.assertEqual(self.frames,{})
        self.assertNotIn("usage",self.data.values)
        self.assertFalse(any(v.startswith("learn_") for v in self.data.values))

    def test_existing_feature_never_overwritten(self):
        self.data.values["learn_1"]=[999]*36
        with self.assertRaisesRegex(ValueError,"already exists"): gm_stata.run()
        self.assertEqual(self.data.values["learn_1"],[999]*36)
        self.assertEqual(self.frames,{})

    def test_outcomes_do_not_guide_gp(self):
        gm_stata.run()
        first=self.frames["p"].values["control_obs"][:]
        weights=np.asarray(self.matrices["ow"])
        self.macros.update(pairs="p2",gpprefix="other_",generate="usage2")
        self.data.values["y"]=[-10000]*36
        gm_stata.run()
        self.assertEqual(first,self.frames["p2"].values["control_obs"])
        np.testing.assert_array_equal(weights,self.matrices["ow"])

    def test_gp_project_record(self):
        path=Path(__file__).parent/("gp_record_"+uuid.uuid4().hex+".json")
        try:
            self.macros["projectpath"]=str(path)
            gm_stata.run()
            record=json.loads(path.read_text())
            self.assertEqual(record["optimizer"],"gp")
            self.assertTrue(record["gp"]["expressions"])
            self.assertIn("scaling",record["gp"])
        finally:
            path.unlink(missing_ok=True)

if __name__=="__main__": unittest.main()
