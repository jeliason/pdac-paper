"""Static linking and shared-library provenance on Linux and macOS."""
from pathlib import Path
import shutil
import subprocess
import pytest
from paper.analysis.native.build_antigen_gate_runner import relink_command,is_library


def test_objects_stay_before_static_libraries_and_native_flags_survive():
    links=['g++','-O3','main.o','model.o','-o','original','core.a','cvode.a','-Wl,-rpath,/libs','/libs/libboost.so.1.90']
    result=relink_command(links,['new-main.o','new-model.o'],Path('diagnostic'))
    assert result==['g++','-O3','new-main.o','new-model.o','-o','diagnostic','core.a','cvode.a','-Wl,-rpath,/libs','/libs/libboost.so.1.90']


@pytest.mark.parametrize('path',['core.a','libboost.dylib','libboost.so','/libs/libboost.so.1.90.0'])
def test_linked_libraries_enter_the_build_fingerprint(path):
    assert is_library(path)


def test_link_replacement_requires_original_objects():
    with pytest.raises(ValueError,match='no executable objects'):
        relink_command(['g++','-o','original','core.a'],['new.o'],'diagnostic')


def test_generated_command_links_an_actual_static_archive(tmp_path):
    compiler=shutil.which('c++');archiver=shutil.which('ar')
    if not compiler or not archiver:pytest.skip('C++ compiler and archiver required')
    (tmp_path/'answer.cpp').write_text('int answer(){return 42;}\n')
    (tmp_path/'main.cpp').write_text('int answer(); int main(){return answer()==42?0:1;}\n')
    for name in ('answer','main'):
        subprocess.run([compiler,'-c',str(tmp_path/(name+'.cpp')),'-o',str(tmp_path/(name+'.o'))],check=True,capture_output=True)
    library=tmp_path/'libanswer.a'
    subprocess.run([archiver,'rcs',str(library),str(tmp_path/'answer.o')],check=True,capture_output=True)
    binary=tmp_path/'check'
    cmd=relink_command([compiler,'old.o','-o','old',str(library)],[tmp_path/'main.o'],binary)
    subprocess.run(cmd,check=True,capture_output=True)
    subprocess.run([str(binary)],check=True)
