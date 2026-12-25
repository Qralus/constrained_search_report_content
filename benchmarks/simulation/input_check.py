"""Recompute RF statistics from the supplied genes and verify score normalization."""
from experiment import *
import math, statistics, re, tempfile

def check():
    with (HERE/'inputs/table1_verified.tsv').open(encoding='utf8') as f:
        ref=list(csv.DictReader(f,delimiter="\t"))
    assert len(ref)==6
    for row in ref:
        k=row['name']
        case=audit.Case(k)
        assert case.den==int(row['denominator']) and case.m==int(row['genes'])
        assert math.isclose(int(row['F'])/case.den,float(row['Q']),abs_tol=1e-12)
        gene=inp(k)
        assert digest(gene)==row["input_sha"]
        nw=gene.read_text().splitlines()
        assert len(nw)==case.m
        rf=[len(audit.unrooted(t,case.bits,k)^case.target)/(2*(case.n-3)) for t in nw]
        percentiles=statistics.quantiles(rf,n=100,method='inclusive')
        x=dict(nRF_mean=statistics.mean(rf),nRF_sample_sd=statistics.stdev(rf),
               nRF_p05=percentiles[4],nRF_p95=percentiles[94])
        assert all(abs(v-float(row[f]))<1e-10 for f,v in x.items())
        if '--scores' in sys.argv:
            raw=(STUDY/'data'/k/'species_tree.nw').read_text().strip()
            truth=re.sub(r':[^,();]+','',raw)
            assert audit.unrooted(truth,case.bits,k)==case.target
            exe=checked_exe('first8')
            with tempfile.TemporaryDirectory(dir=HERE) as tmp:
                wd=Path(tmp)
                pair=wd/'truth.nw'
                pair.write_text(truth+'\n'+truth+'\n',encoding='ascii')
                scores,_=native([exe,gene,'-',0,5000,pair],wd,'score.log')
            parts=scores.strip().split('\t')
            assert int(parts[6])==int(parts[7])==int(row['F'])
            print('PASS',k,'full quartet count',row['F'])
        print('PASS',k,case.m,'gene trees; mean nRF',x['nRF_mean'])
if __name__=='__main__':check()
