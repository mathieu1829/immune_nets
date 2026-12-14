import unittest
from pathlib import Path
from immune_nets.factories import ImmuneRepertoireFactory
from immune_nets.cluster.initialAnalysisClusterJob import runProcesses

class TestInitialAnalysisClusterJob(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        testDataPath = Path(__file__).parent / "test_data"
        covid0Path = testDataPath / "covid_test_clonotypes_0.csv"
        covid1Path = testDataPath / "covid_test_clonotypes_1.csv"
        healthy0Path = testDataPath / "healthy_test_clonotypes_0.csv"
        healthy1Path = testDataPath / "healthy_test_clonotypes_1.csv"
        cls.all_repertoires = {
                                "covid": [
                                    ImmuneRepertoireFactory.from_10x_csv(path=covid0Path, name=f"test covid 0", desc="test repertoire"),
                                    ImmuneRepertoireFactory.from_10x_csv(path=covid1Path, name=f"test covid 1", desc="test repertoire"),
                                    ],
                                "healthy": [
                                    ImmuneRepertoireFactory.from_10x_csv(path=healthy0Path, name=f"test healthy 0", desc="test repertoire"),
                                    ImmuneRepertoireFactory.from_10x_csv(path=healthy1Path, name=f"test healthy 1", desc="test repertoire"),
                                    ]
                                }
    def test_clusterJob(self):
        runProcesses(self.all_repertoires, run_id=0, numOfTrials=3, testCase=True)

if __name__ == '__main__':
    unittest.main()

