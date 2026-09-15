import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import yaml

spec=importlib.util.spec_from_file_location('bayes_simulations', Path(__file__).resolve().parents[1] / 'scripts/bayes_simulations.py')
sim=importlib.util.module_from_spec(spec);spec.loader.exec_module(sim)

class ClinicalScenarioTests(unittest.TestCase):
    def workspace(self, root, days):
        model=root/'model'; (model/'scenarios').mkdir(parents=True)
        for arm in ['baseline_no_treatment','clinical_progression','gvax_neoadjuvant_zheng2022','gvax_nivo_neoadjuvant_zheng2022']:
            (model/f'scenarios/{arm}.yaml').write_text(yaml.safe_dump({'sim_config':{'time_units':'day','stop_time':days if arm=='clinical_progression' else 21}}))
        (model/'resources/cpp').mkdir(parents=True)
        for name in ['param_all.xml','drug_metadata.yaml']:
            (model/'resources/cpp'/name).write_text('fixture')
        (model/'resources/cpp/healthy_state.yaml').write_text('evolve: {}\n')
        for pool in ['data/rockfish/pool','data/rockfish/selected_flow/pool']:
            p=root/pool;p.mkdir(parents=True)
            (p/'theta.csv').write_text('sample_index,k\n0,1\n')
            (p/'pool_meta.json').write_text('{"n_total":1}')
        (root/'simulator-build').mkdir();(root/'simulator-build/qsp_sim').write_text('fixture')
        (root/'build').mkdir()
        owners=['qspio-pdac','qsp-codegen','qsp-hpc-tools','pdac-paper']
        (root/'build/config.json').write_text(json.dumps({'roots':{k:str(model) for k in owners},'sources':{k:{'files':{}} for k in owners},'tag':'test','pool_root':str(root/'raw'),'prep_python':'python'}))
    def test_methods_growth_uses_model_scenario(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);self.workspace(root,365)
            sim.stage(root,smoke=True)
            p=json.loads((root/'build/simulation-smoke/training.json').read_text())
            clinical=p['worker']['scenarios'][1]
            self.assertEqual(Path(clinical['scenario_yaml']),root/'model/scenarios/clinical_progression.yaml')
            self.assertEqual(p['worker']['t_end_days'],365)
    def test_short_growth_window_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);self.workspace(root,21)
            with self.assertRaisesRegex(ValueError,'90 days'):
                sim.stage(root,smoke=True)
    def test_local_scheduler_settings_are_recorded_without_submission(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); self.workspace(root, 365)
            with patch.dict(sim.os.environ, {
                'SBATCH_ACCOUNT': 'example-allocation',
                'SBATCH_PARTITION': 'example-cpu',
                'QSP_MODULES': 'compiler/1 "library with spaces"',
            }, clear=True):
                sim.stage(root, smoke=True)
            script = (root / 'build/simulation-smoke/training.sbatch').read_text()
            self.assertIn('#SBATCH --account=example-allocation', script)
            self.assertIn('#SBATCH --partition=example-cpu', script)
            self.assertIn("module load compiler/1 'library with spaces'", script)
            self.assertNotIn('apopel1', script)

    def test_no_site_defaults_when_environment_is_empty(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); self.workspace(root, 365)
            with patch.dict(sim.os.environ, {}, clear=True):
                sim.stage(root, smoke=True)
            script = (root / 'build/simulation-smoke/training.sbatch').read_text()
            self.assertNotIn('#SBATCH --account', script)
            self.assertNotIn('#SBATCH --partition', script)
            self.assertNotIn('module load', script)

if __name__=='__main__':unittest.main()
