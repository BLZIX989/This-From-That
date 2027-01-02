import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from research_frontier import build,keyed,outputs
class FrontierTests(unittest.TestCase):
    def test_full_coverage(self):
        j=build()
        self.assertEqual(j["package_count"],len(j["contracts"]))
        self.assertTrue(all(r["experiment"] and r["stop_or_falsifier"] and r["deliverable"] for r in j["contracts"]))
        self.assertEqual(set(j["topological_order"]),{r["id"] for r in j["contracts"]})
    def test_topological_sequence(self):
        j=build();pos={k:i for i,k in enumerate(j["topological_order"])}
        for r in j["contracts"]:
            self.assertTrue(all(pos[x]<pos[r["id"]] for x in r["all_prerequisites"]))
            self.assertTrue(all(pos[x]>pos[r["id"]] for x in r["downstream_packages"]))
    def test_evidence_scopes_and_reproducibility(self):
        j=build()
        self.assertTrue(all(r["limit"] and r["sha256"] for r in j["evidence"]))
        self.assertEqual(outputs(j),outputs(build()))
    def test_duplicate_rejected(self):
        with self.assertRaises(ValueError):keyed([{"x":"a"},{"x":"a"}],"x")
if __name__=="__main__":unittest.main()
