#!/usr/bin/env python3
import os
import sys
import numpy as np
import pandas as pd
from collections import OrderedDict
import warnings
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.stats.distributions import chi2


def read_table_auto(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep=None, engine="python")

def load_cts(cts_path: str) -> pd.DataFrame:
    cts = read_table_auto(cts_path)
    if "gene_id" not in cts.columns or "peak" not in cts.columns:
        raise ValueError("cts must contain gene_id and peak; all other columns are samples")
    sample_cols = [c for c in cts.columns if c not in ["gene_id", "peak"]]
    if not sample_cols:
        raise ValueError("cts has no sample columns after gene_id/peak")
    cts[sample_cols] = cts[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    return cts

def load_anno(anno_path: str) -> pd.DataFrame:
    anno = read_table_auto(anno_path)
    need = {"peak", "gene", "strand", "coord"}
    miss = need - set(anno.columns)
    if miss:
        raise ValueError(f"anno is missing columns: {miss}; required: peak/gene/strand/coord")
    anno = anno[["peak", "gene", "strand", "coord"]].copy()
    anno["coord"] = pd.to_numeric(anno["coord"], errors="coerce")
    anno = anno.dropna(subset=["coord"])
    anno["coord"] = anno["coord"].astype(int)
    anno = anno.drop_duplicates(subset=["peak"])
    return anno

def load_samples(samples_path: str) -> pd.DataFrame:
    samp = read_table_auto(samples_path)
    if "sample_id" not in samp.columns or "condition" not in samp.columns:
        raise ValueError("samples must contain sample_id and condition; covariate columns are optional")
    samp = samp.copy()
    samp = samp.rename(columns={"sample_id": "sample"})
    return samp


def getpositionfactors_from_peaks(anno: pd.DataFrame, lengthfilter: int = 25):
    """
    Return the same structure as LABRAT:
      posfactors[Gene][peak] = positionfactor (0..1)
    Use the LABRAT lengthfilter merging, mvalues and PF=m/(n-1) rules.
    """
    lengthfilter = int(lengthfilter)


    txends = {}
    for gene, gdf in anno.groupby("gene", sort=False):
        strands = gdf["strand"].dropna().unique().tolist()
        if len(strands) != 1:

            continue
        strand = strands[0]

        ends = gdf["coord"].drop_duplicates().tolist()
        if not ends:
            continue
        txends[gene] = [strand, ends]


    s_txends = {}
    for gene in txends:
        strand = txends[gene][0]
        coords = txends[gene][1]
        if strand == '+':
            sortedcoords = sorted(coords)
        else:
            sortedcoords = sorted(coords, reverse=True)
        s_txends[gene] = sortedcoords


    mvalues = {}
    for gene in s_txends:
        mvalues[gene] = {}
        currentendcoord = s_txends[gene][0]
        currentmvalue = 0
        mvalues[gene][currentendcoord] = 0
        for endcoord in s_txends[gene][1:]:
            if abs(endcoord - currentendcoord) <= lengthfilter:
                mvalues[gene][endcoord] = currentmvalue
                currentendcoord = endcoord
            else:
                mvalues[gene][endcoord] = currentmvalue + 1
                currentmvalue = currentmvalue + 1
                currentendcoord = endcoord


    posfactors = {}
    for gene, gdf in anno.groupby("gene", sort=False):
        if gene not in mvalues:
            continue
        if len(set(mvalues[gene].values())) == 1:
            continue
        n = len(set(mvalues[gene].values()))
        posfactors[gene] = {}
        strand = gdf["strand"].iloc[0]
        for _, r in gdf.iterrows():
            peak = r["peak"]
            coord = int(r["coord"])
            m = mvalues[gene][coord]
            posfactor = m / float(n - 1)
            posfactors[gene][peak] = posfactor

    return posfactors


def calculatepsi_from_peak_counts(positionfactors, sample_peak_counts: dict, librarytype: str):
    """
    sample_peak_counts: {peak: count} (count is LABRAT 3pseq 'counts' or RNAseq 'tpm')
    """
    txtpms = sample_peak_counts
    genetpms = {}
    posfactorgenetpms = {}
    psis = {}


    for gene in positionfactors:
        genetpms[gene] = []
        posfactorgenetpms[gene] = []
        for transcript in positionfactors[gene]:

            tid = transcript.split('.')[0]
            if tid not in txtpms:
                txtpm = 0.0
            else:
                txtpm = float(txtpms[tid])
            genetpms[gene].append(txtpm)
            posfactor = positionfactors[gene][transcript]
            posfactorgenetpms[gene].append(txtpm * posfactor)


    for gene in posfactorgenetpms:
        scaledtpm = sum(posfactorgenetpms[gene])
        totaltpm = sum(genetpms[gene])
        if librarytype == 'RNAseq':
            if totaltpm >= 5:
                psi = scaledtpm / float(totaltpm)
                psis[gene] = float(format(psi, '.3f'))
            else:
                psis[gene] = np.nan
        elif librarytype == '3pseq':
            if totaltpm >= 100:
                psi = scaledtpm / float(totaltpm)
                psis[gene] = float(format(psi, '.3f'))
            else:
                psis[gene] = np.nan

    return psis


def getdpsis_covariate(psifile, samp_conds_file, conditionA, conditionB):
    deltapsidict = OrderedDict()
    pvaluedict = OrderedDict()

    psidf = pd.read_csv(psifile, sep='\t', header=0, index_col=False)

    sampconddf = pd.read_csv(samp_conds_file, sep='\t', index_col=False, header=0)
    colnames = list(sampconddf.columns)
    covariate_columns = [c for c in colnames if 'covariate' in c]

    condasamps = sampconddf.loc[sampconddf['condition'] == conditionA, 'sample'].tolist()
    condbsamps = sampconddf.loc[sampconddf['condition'] == conditionB, 'sample'].tolist()


    colorder = ['Gene'] + condasamps + condbsamps + ['genetype']
    psidf = psidf[colorder]

    print('Condition A samples: ' + (', ').join(condasamps))
    print('Condition B samples: ' + (', ').join(condbsamps))

    samp_conds = OrderedDict({'cond1': condasamps, 'cond2': condbsamps})

    samps = []
    for cond in samp_conds:
        samps += samp_conds[cond]

    genecounter = 0
    for index, row in psidf.iterrows():
        genecounter += 1
        if genecounter % 1000 == 0:
            print('Calculating pvalue for gene {0}...'.format(genecounter))

        d = {}
        d['Gene'] = [row['Gene']] * len(samps)
        d['variable'] = samps

        values = []
        for cond in samp_conds:
            for sample in samp_conds[cond]:
                value = row[sample]
                values.append(value)
        d['value'] = values

        if covariate_columns:
            for covcol in covariate_columns:
                covs = []
                for samp in samps:
                    cov = sampconddf.loc[sampconddf['sample'] == samp, covcol].tolist()[0]
                    covs.append(cov)
                d[covcol] = covs
            covariatestring = '+'.join(covariate_columns)
        else:
            covariatestring = ''

        p = None
        if True in np.isnan(values):
            p = np.nan

        conds = []
        for cond in samp_conds:
            conds += [cond] * len(samp_conds[cond])
        cond1s = []
        cond2s = []
        for cond in conds:
            if cond == 'cond1':
                cond1s.append(1)
                cond2s.append(0)
            elif cond == 'cond2':
                cond1s.append(0)
                cond2s.append(1)
        d['cond1'] = cond1s
        d['cond2'] = cond2s
        d['samples'] = [x + 1 for x in range(len(samps))]

        rowdf = pd.DataFrame.from_dict(d)

        cond1meanpsi = float(format(np.mean(rowdf.query('cond1 == 1').value.dropna()), '.3f'))
        cond2meanpsi = float(format(np.mean(rowdf.query('cond2 == 1').value.dropna()), '.3f'))
        deltapsi = cond2meanpsi - cond1meanpsi
        deltapsi = float(format(deltapsi, '.3f'))
        deltapsidict[row['Gene']] = deltapsi

        if not p:
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore')

                possible_start_params = [0, 0, 1, -1, 2, -2]
                numberoftries = -1
                for param in possible_start_params:
                    if p is not None and not np.isnan(p):
                        break
                    numberoftries += 1
                    try:
                        if covariatestring:
                            md = smf.mixedlm('value ~ cond1' + '+' + covariatestring, data=rowdf, groups='samples', missing='drop')
                        else:
                            md = smf.mixedlm('value ~ cond1', data=rowdf, groups='samples', missing='drop')
                        if numberoftries == 0:
                            mdf = md.fit(reml=False)
                        else:
                            mdf = md.fit(reml=False, start_params=[param])

                        if covariatestring:
                            nullmd = smf.mixedlm('value ~ ' + covariatestring, data=rowdf, groups='samples', missing='drop')
                        else:
                            nullmd = smf.mixedlm('value ~ 1', data=rowdf, groups='samples', missing='drop')
                        if numberoftries == 0:
                            nullmdf = nullmd.fit(reml=False)
                        else:
                            nullmdf = nullmd.fit(reml=False, start_params=[param])

                        LR = 2 * (mdf.llf - nullmdf.llf)
                        p = chi2.sf(LR, df=1)
                    except (ValueError, np.linalg.LinAlgError):
                        p = np.nan

        pvaluedict[row['Gene']] = float('{:.2e}'.format(p))

    pvalues = list(pvaluedict.values())
    pvaluesformultitest = [pval for pval in pvalues if str(pval) != 'nan']
    fdrs = list(multipletests(pvaluesformultitest, method='fdr_bh')[1])
    fdrs = [float('{:.2e}'.format(fdr)) for fdr in fdrs]

    fdrswithnas = []
    fdrindex = 0
    for pvalue in pvalues:
        if str(pvalue) != 'nan':
            fdrswithnas.append(fdrs[fdrindex])
            fdrindex += 1
        else:
            fdrswithnas.append(np.nan)

    deltapsis = list(deltapsidict.values())
    psidf = psidf.assign(deltapsi=deltapsis)
    psidf = psidf.assign(pval=pvalues)
    psidf = psidf.assign(FDR=fdrswithnas)

    fn = os.path.abspath(psifile) + '.pval'
    psidf.to_csv(fn, sep='\t', index=False, float_format='%.3g', na_rep='NA')


    outdf = pd.read_csv(fn, sep='\t', header=0)
    rename_map = {}
    if "Gene" in outdf.columns:
        rename_map["Gene"] = "gene_id"
    if "FDR" in outdf.columns:
        rename_map["FDR"] = "padj"
    outdf = outdf.rename(columns=rename_map)
    outdf.to_csv(fn, sep='\t', index=False, float_format='%.3g', na_rep='NA')


    print("Result saved:", fn)


def main(cts_path, anno_path, samples_path, conditionA, conditionB, librarytype, lengthfilter=25):
    cts = load_cts(cts_path)
    anno = load_anno(anno_path)
    samples = load_samples(samples_path)


    anno = anno[anno["peak"].isin(cts["peak"])].copy()


    print("Calculating position factors from peaks (LABRAT rules)...")
    positionfactors = getpositionfactors_from_peaks(anno, lengthfilter=lengthfilter)
    print("Done with position factors!")


    sample_cols = [c for c in cts.columns if c not in ["gene_id", "peak"]]


    valid_samples = set(samples["sample"].tolist())
    sample_cols = [c for c in sample_cols if c in valid_samples]
    if len(sample_cols) == 0:
        raise ValueError("No samples.sample_id values match the count column names")


    psi_dfs = []
    cts_peak = cts.set_index("peak")

    for samplename in sample_cols:

        sample_peak_counts = cts_peak[samplename].to_dict()
        psis = calculatepsi_from_peak_counts(positionfactors, sample_peak_counts, librarytype)
        psidf = pd.DataFrame.from_dict(psis, orient='index')
        psidf.reset_index(level=0, inplace=True)
        psidf.columns = ['Gene', samplename]
        psi_dfs.append(psidf)


    bigpsidf = psi_dfs[0]
    for df in psi_dfs[1:]:
        bigpsidf = pd.merge(bigpsidf, df, on='Gene', how='outer')


    bigpsidf["genetype"] = "NA"

    psi_out = "LABRAT.psis"
    bigpsidf.to_csv(psi_out, sep='\t', index=False, na_rep='NA')
    print("PSI saved:", os.path.abspath(psi_out))



    samp_out = "LABRAT.sampconds.tsv"
    samples[["sample", "condition"] + [c for c in samples.columns if "covariate" in c]].to_csv(
        samp_out, sep="\t", index=False
    )

    getdpsis_covariate(psi_out, samp_out, conditionA, conditionB)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cts", required=True)
    ap.add_argument("--anno", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--conditionA", required=True)
    ap.add_argument("--conditionB", required=True)
    ap.add_argument("--librarytype", choices=["RNAseq", "3pseq"], default="3pseq")
    ap.add_argument("--lengthfilter", type=int, default=25)
    args = ap.parse_args()

    main(
        cts_path=args.cts,
        anno_path=args.anno,
        samples_path=args.samples,
        conditionA=args.conditionA,
        conditionB=args.conditionB,
        librarytype=args.librarytype,
        lengthfilter=args.lengthfilter
    )
