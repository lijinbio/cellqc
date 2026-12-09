# vim: set noexpandtab tabstop=2 shiftwidth=2 softtabstop=-1 fileencoding=utf-8:
"""Post-processing for downstream integration. Writes the final matrix.

Prefixes the cell barcode with the sample ID, indexes features by Cell Ranger gene ID, drops the
`raw` layer, and attaches the nuclear fraction when it was computed. The nuclear
fraction input is absent for samples with no Cell Ranger BAM (detected at DAG
construction), so its presence is checked rather than assumed. When the
nuclear-fraction step ran but failed, the matrix is written without it, exactly
as for a sample with no BAM, and the status message says why.

This is the last stage: its output is the matrix a user takes away, alongside
`.obs` and `.var` as gzipped TSVs. It is written to `postproc/` and published to
`result/{sample}.h5ad` by the `publish` rule only once the `qcstatus` checkpoint
has seen this sample through every required step, so `result/` never holds the
placeholder a failed or skipped step leaves behind.
"""

import anndata as ad
import h5py
import pandas as pd
import scanpy as sc

from cellqc import qcstatus, qcutil

infile = snakemake.input['h5ad']
metafile = snakemake.input.get('nf', None)
nf_status = snakemake.input.get('nf_status', None)
sampleid = snakemake.params['sampleid']
outfile = snakemake.output['h5ad']
out_obs = snakemake.output['obs']
out_var = snakemake.output['var']


def add_metadata(indata, metadata, what):
	common = indata.obs.index.intersection(metadata.index)
	if len(common) == 0:
		raise ValueError(
			f'{sampleid}: no barcode overlap between the matrix and {what}. '
			'Refusing to write a matrix with a silently empty annotation.'
			)
	if len(common) < len(indata.obs.index):
		# Report rather than drop: subsetting the matrix to whatever an
		# annotation happens to cover is how cells disappear unnoticed.
		print(
			f'[postproc] {sampleid}: WARNING {what} covers {len(common)}/{len(indata.obs.index)} '
			'cells; the remainder get NaN and are KEPT',
			flush=True,
			)
	metadata = metadata.reindex(indata.obs.index)
	for h in metadata.columns:
		indata.obs[h] = metadata[h].to_numpy()
	return indata


def restore_legacy_features(result, filtered):
	"""Join the filtered H5 feature table to v0.3.x rows without reading counts."""
	with h5py.File(filtered, 'r') as h5:
		if 'matrix' in h5:
			features = h5['matrix/features']
			if 'gene_id' in features:
				raise ValueError(f'{filtered}: probe-level matrix; a gene-level reference is required.')
			reference = pd.DataFrame(index=features['id'].asstr()[:])
			reference['gene_symbol'] = features['name'].asstr()[:]
			reference['feature_types'] = features['feature_type'].asstr()[:]
			if 'genome' in features:
				reference['genome'] = features['genome'].asstr()[:]
			reference = reference.loc[reference['feature_types'].eq('Gene Expression')]
		else:
			# Legacy Cell Ranger H5 files have one group per genome.
			if len(h5) != 1:
				raise ValueError(f'{filtered}: ambiguous legacy reference with {len(h5)} genome groups.')
			features = next(iter(h5.values()))
			reference = pd.DataFrame({'gene_symbol': features['gene_names'].asstr()[:]},
				index=features['genes'].asstr()[:])

	ids = result.var['gene_ids']
	if (not reference.index.is_unique or not ids.is_unique or len(ids) != len(reference)
			or not ids.isin(reference.index).all()):
		raise ValueError('Intermediate gene_ids and reference GEX IDs must match one-to-one.')
	aligned = reference.loc[ids.to_numpy()]
	for key in aligned:
		result.var[key] = aligned[key].to_numpy()


def main(st):
	x = sc.read_h5ad(infile)
	n_in = x.n_obs

	# Clean x.raw -- carrying a stale raw layer through integration is a common
	# source of silently mismatched matrices.
	result = ad.AnnData(X=x.X, obs=x.obs.copy(), var=x.var.copy(), uns=dict(x.uns))
	for obsm in x.obsm_keys():
		result.obsm[obsm] = x.obsm[obsm]

	nf_file, nf_unavailable = metafile, None
	if nf_file and not qcstatus.usable(nf_status):
		rows = qcstatus.read_status(nf_status)
		nf_unavailable = qcstatus.reason(rows[0]) if rows else 'nuclear_fraction recorded no status'
		nf_file = None

	if nf_file:
		metadata = pd.read_csv(nf_file, header=0, index_col=0, sep='\t')
		result = add_metadata(result, metadata, 'the nuclear fraction table')
		result.uns['cellqc_nuclear_fraction'] = True
	else:
		# Recorded explicitly so a missing column is never mistaken downstream
		# for a computed-and-zero one.
		result.uns['cellqc_nuclear_fraction'] = False
		why = nf_unavailable or 'no Cell Ranger BAM for this sample'
		if nf_unavailable:
			st.note(f'written without the nuclear fraction ({why})')
		print(f'[postproc] {sampleid}: no nuclear fraction ({why})', flush=True)

	result.obs.index = sampleid + '_' + result.obs.index.astype(str)
	result.obs['sampleid'] = sampleid
	if 'gene_symbol' not in result.var:
		try:
			restore_legacy_features(result, snakemake.input['filtered'])
			qcutil.set_feature_axis(result, infile)
		except (KeyError, ValueError, OSError) as exc:
			raise ValueError(f'{infile}: legacy feature recovery failed ({exc}). '
				'Verify the original filtered H5 and rerun filterbycount and downstream stages.') from exc
		print(f'[postproc] {sampleid}: restored legacy feature annotations by gene ID; '
			'QC metrics and cell selection are from the earlier run.', flush=True)
	else:
		qcutil.set_feature_axis(result, infile)

	assert result.n_obs == n_in, f'{sampleid}: postproc changed the cell count {n_in} -> {result.n_obs}'
	result.write_h5ad(outfile, compression='gzip')
	qcutil.write_obs_var(result, out_obs, out_var)
	print(f'[postproc] {sampleid}: {result.n_obs} cells x {result.n_vars} genes written', flush=True)


if __name__ == '__main__':
	qcstatus.run(snakemake, 'postproc', main, requires=snakemake.input['upstream'])
