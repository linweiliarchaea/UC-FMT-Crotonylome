"""Render the revised study figures from authorized local exports."""
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

src, out = map(lambda p: Path(p).resolve(), sys.argv[1:])
if not __debug__:
    raise RuntimeError("Run Python without -O to enable study checks")
out.mkdir(parents=True, exist_ok=False)
for i in range(1,5):
    name = 'Fig'+str(i)
    shutil.copytree(Path(__file__).parent/name, out/name)

def run(folder, script, *args):
    subprocess.run([sys.executable,script,*args],cwd=out/folder,check=True)

shutil.copy(src/'samples.csv',out/'Fig1')
run('Fig1','analyse.py',src)
run('Fig1','plot.py')
for key,n in [('RNR',16995),('week',23722),('interaction',11335)]:
    file = src/f'limma_{key}.csv'
    df = pd.read_csv(file, low_memory=False)
    assert len(df)==n and not df.duplicated(['dataset','Contrast','Feature']).any()
    for _, block in df.groupby(['dataset','Contrast']):
        assert np.allclose(block.FDR, false_discovery_control(block['P.Value']))
    if key != 'week':
        shutil.copy(file,out/'Fig3')
    if key == 'RNR':
        shutil.copy(file,out/'Fig2')
    if key == 'interaction':
        w = df[df.Contrast=='DID_W12_vs_W0']
        assert len(w)==2645 and (w.FDR<.05).sum()==1
        assert ((w.log2FC.abs()>=np.log2(1.5)) & (w['P.Value']<.05)).sum()==157
        assert not (df.loc[df.Contrast=='Global_interaction','FDR']<.05).any()
        w.to_csv(out/'Fig4/W12.csv',index=False)
run('Fig2','plot.py')
run('Fig3','select_features.py')
run('Fig3','plot.py')
run('Fig4','plot.py')
