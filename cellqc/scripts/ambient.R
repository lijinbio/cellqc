# vim: set noexpandtab tabstop=2:
#
# Ambient RNA estimation and correction.
#
# `method` is the ONE method whose corrected counts are written. Methods in
# `compare` are run for their contamination estimate only and never touch the
# output matrix -- they exist so that disagreement between methods is visible,
# not so a correction can be picked after seeing which one flatters the
# downstream result.

suppressPackageStartupMessages({
	library(SoupX)
	library(DropletUtils)
	library(Matrix)
})

crdir=snakemake@input[[1]]
outh5=snakemake@output[[1]]
outcontam=snakemake@output[[2]]
outpdf=snakemake@output[[3]]
outpng=snakemake@output[[4]]
sampleid=snakemake@params[['sampleid']]
method=snakemake@params[['method']]
compare=snakemake@params[['compare']]
seed=snakemake@params[['seed']]

source(snakemake@params[['guard']])

set.seed(seed)

filt_h5=file.path(crdir, 'filtered_feature_bc_matrix.h5')
raw_h5=file.path(crdir, 'raw_feature_bc_matrix.h5')

## ---- Gene identifiers ------------------------------------------------------
# Every matrix uses the exact Cell Ranger IDs. Symbols are annotations and can
# occur on any number of rows, including names that already end in .1 or -1.
read_genes=function(path) {
	sce=read10xCounts(path, col.names=TRUE, row.names='id')
	if ('Type' %in% names(rowData(sce))) {
		gex=rowData(sce)$Type %in% 'Gene Expression'
		if (!all(gex)) sce=sce[gex, , drop=FALSE]
	}
	ids=as.character(rowData(sce)$ID)
	if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
		stop(sprintf('%s must contain unique, nonempty Cell Ranger gene IDs', basename(path)))
	if (!identical(rownames(sce), ids))
		stop(sprintf('%s row names differ from its Cell Ranger IDs', basename(path)))
	sce
}

align_features=function(x, source) {
	ids=rownames(x)
	key=rownames(filtered)
	if (identical(ids, key)) return(x)
	pos=match(key, ids)
	if (length(ids)!=length(key) || anyNA(pos) || anyDuplicated(ids))
		stop(sprintf('%s feature IDs do not match the filtered Cell Ranger IDs', source))
	x[pos, , drop=FALSE]
}

## ---- Figure ----------------------------------------------------------------
# Drawn from sc$fit rather than letting autoEstCont plot, so the estimate runs
# once and the PDF and PNG are the same figure (autoEstCont is called with
# doPlot=FALSE).
plot_soupx=function(fit) {
	rhoProbes=seq(0, 1, 0.001)
	v2=(fit$priorRhoStdDev/fit$priorRho)^2
	k=1+v2^-2/2*(1+sqrt(1+4*v2))
	theta=fit$priorRho/(k-1)
	prior=dgamma(rhoProbes, k, scale=theta)
	plot(rhoProbes, fit$posterior, type='l', xlim=c(0, 1),
		ylim=c(0, max(c(prior, fit$posterior))), frame.plot=FALSE,
		xlab='Contamination fraction', ylab='Probability density',
		main=sprintf('%s: SoupX rho = %.3f', sampleid, fit$rhoEst))
	lines(rhoProbes, prior, lty=2)
	abline(v=fit$rhoEst, col='red')
	legend('topright', bty='n',
		legend=c(sprintf('prior %g (+/-%g)', fit$priorRho, fit$priorRhoStdDev),
			sprintf('posterior %.3f (%.3f, %.3f)', fit$rhoEst, fit$rhoFWHM[1], fit$rhoFWHM[2])),
		lty=c(2, 1), col=c('black', 'black'))
}

plot_decontx=function(contamination) {
	hist(contamination, breaks=50, col='grey70', border='white',
		main=sprintf('%s: DecontX contamination (mean %.3f)', sampleid, mean(contamination)),
		xlab='Per-cell contamination fraction')
	abline(v=mean(contamination), col='red')
}

draw=function(fn) {
	pdf(outpdf, width=6, height=4.5); fn(); dev.off()
	png(outpng, width=6, height=4.5, units='in', res=300); fn(); dev.off()
}

## ---- SoupX -----------------------------------------------------------------
# load10X constructs the channel before callers can align raw and filtered rows.
# Seurat 5.5.1 Read10X also leaves rownames unset with unique.features=FALSE.
# Read the MEX sidecars literally for the legacy and v3 layouts.
read_raw_mex=function() {
	dir=file.path(crdir, 'raw_feature_bc_matrix')
	v3=dir.exists(dir)
	if (!v3) {
		dir=list.dirs(file.path(crdir, 'raw_gene_bc_matrices'), recursive=FALSE)
		if (length(dir)!=1L) stop('Expected one Cell Ranger raw gene matrix directory')
	}
	mex_file=function(name) {
		path=file.path(dir, name)
		if (file.exists(path)) path else paste0(path, '.gz')
	}
	read_tsv=function(name) utils::read.delim(mex_file(name), header=FALSE,
		colClasses='character', na.strings=character(), quote='', comment.char='')
	features=read_tsv(if (v3) 'features.tsv' else 'genes.tsv')
	raw=as(Matrix::readMM(mex_file('matrix.mtx')), 'CsparseMatrix')
	dimnames(raw)=list(features[[1]], read_tsv('barcodes.tsv')[[1]])
	if (v3) raw=raw[features[[3]] %in% 'Gene Expression', , drop=FALSE]
	raw
}

run_soupx=function() {
	# Prefer the matrices used by load10X when present. HDF5-only outs are
	# common as well; both readers join to the same filtered HDF5 ID axis.
	has_mex=any(dir.exists(file.path(crdir, c('raw_feature_bc_matrix', 'raw_gene_bc_matrices'))))
	raw=if (has_mex) read_raw_mex() else counts(read_genes(raw_h5))
	raw=align_features(raw, 'Raw matrix')
	# autoEstCont uses the graph clusters; k-means labels and t-SNE are display
	# metadata in load10X and do not enter the estimate. Support count and multi.
	cluster_files=file.path(crdir, 'analysis', 'clustering',
		c('gene_expression_graphclust', 'gex/graphclust', 'graphclust'), 'clusters.csv')
	cluster_file=cluster_files[file.exists(cluster_files)][1]
	if (is.na(cluster_file)) stop('Missing Cell Ranger graph clusters for SoupX')
	clusters=utils::read.csv(cluster_file, colClasses='character')
	cells=colnames(filtered)
	if (!all(cells %in% clusters$Barcode))
		clusters$Barcode=sub('-1$', '', clusters$Barcode)
	if (anyDuplicated(clusters$Barcode) || !all(cells %in% clusters$Barcode))
		stop('Cell Ranger graph clusters do not match the filtered barcodes')
	sc=SoupChannel(as(raw, 'dgCMatrix'), as(counts(filtered), 'dgCMatrix'))
	sc=setClusters(sc, setNames(clusters$Cluster, clusters$Barcode))
	sc=autoEstCont(sc, doPlot=FALSE, forceAccept=TRUE, verbose=TRUE)
	rho=sc$fit$rhoEst
	list(
		contamination=setNames(rep(rho, ncol(sc$toc)), colnames(sc$toc)),
		global=rho,
		counts=align_features(adjustCounts(sc, roundToInt=TRUE), 'SoupX result'),
		plot=function() plot_soupx(sc$fit)
		)
}

## ---- DecontX ---------------------------------------------------------------
run_decontx=function() {
	bg=if (file.exists(raw_h5)) align_features(read_genes(raw_h5), 'Raw matrix') else NULL
	res=decontX(filtered, background=bg, seed=seed)
	cont=res$decontX_contamination
	names(cont)=colnames(res)
	list(
		contamination=cont,
		global=mean(cont),
		# decontX returns fractional counts; round so the matrix stays integer
		# UMI counts, which every downstream count-based model assumes.
		counts=align_features(round(assay(res, 'decontXcounts')), 'DecontX result'),
		plot=function() plot_decontx(cont)
		)
}

# The figure for a sample whose applied method failed: the slot in both reports
# says what happened instead of showing nothing, or a stale figure.
plot_failed=function(m, why) {
	plot.new()
	title(main=sprintf('%s: %s failed', sampleid, m))
	text(0.5, 0.62, paste(strwrap(why, width=70), collapse='\n'), cex=0.75)
	text(0.5, 0.25, 'Uncorrected Cell Ranger counts were used downstream.', cex=0.85, font=2)
}

runners=list(soupx=run_soupx, decontx=run_decontx)

methods=unique(c(method, compare))
methods=methods[methods!='none']

if ('decontx' %in% methods) suppressPackageStartupMessages(library(celda))

cellqc_guard('ambient', {
	filtered=read_genes(filt_h5)

	# Each method is run on its own. A method that fails on this sample -- SoupX's
	# autoEstCont finds no marker genes in a low-complexity channel -- is recorded
	# and the others still run. If it is the applied method, the sample falls back
	# to the uncorrected counts (the `none` path) rather than being lost: ambient
	# correction improves a matrix, it is not what makes one usable.
	estimates=list()
	failures=list()
	corrected=NULL
	for (m in methods) {
		cat(sprintf('[ambient] %s: running %s (%s)\n', sampleid, m,
			if (m==method) 'APPLIED to counts' else 'comparison only, not applied'))
		# Re-seed before EACH method. SoupX::adjustCounts(roundToInt=TRUE) does
		# randomised rounding (rbinom on the fractional part), so the corrected count
		# matrix is stochastic -- v0.1.0 seeded nothing and therefore produced a
		# slightly different integer matrix on every run, which propagated to
		# pct_counts_mt and flipped cells sitting near the mitochondrial threshold.
		# Seeding per method also makes each method's result independent of which
		# other methods run and in what order.
		set.seed(seed)
		est=tryCatch(runners[[m]](), error=function(e) e)
		if (inherits(est, 'error')) {
			failures[[m]]=cellqc_clean(conditionMessage(est))
			cat(sprintf('[ambient] %s: %s FAILED: %s\n', sampleid, m, failures[[m]]), file=stderr())
			if (m!=method) cellqc_substep(paste0('ambient.', m), 'failed', failures[[m]])
			next
		}
		estimates[[m]]=est
		if (m==method) corrected=est$counts
		else cellqc_substep(paste0('ambient.', m), 'ok', 'comparison only, not applied')
	}

	# The method whose counts were actually written: `method`, or `none` after a
	# fallback. The contamination table's `applied` column follows it.
	applied=method
	if (method=='none') {
		corrected=counts(filtered)
		draw(function() { plot.new(); title(main=sprintf('%s: no ambient correction applied', sampleid)) })
	} else if (is.null(corrected)) {
		applied='none'
		corrected=counts(filtered)
		draw(function() plot_failed(method, failures[[method]]))
		cellqc_fallback(sprintf('%s failed (%s); uncorrected Cell Ranger counts used', method, failures[[method]]))
	} else {
		draw(estimates[[method]]$plot)
	}

	## ---- Write the corrected matrix --------------------------------------------
	tot_before=sum(counts(filtered))
	tot_after=sum(corrected)

	write10xCounts(
		outh5, corrected,
		barcodes=colnames(corrected),
		gene.id=rownames(filtered),
		gene.symbol=as.character(rowData(filtered)$Symbol),
		type='HDF5', version='3', overwrite=TRUE
		)

	## ---- Contamination table ---------------------------------------------------
	# Long format, one row per method, so applied and comparison-only estimates sit
	# side by side and can never be confused for one another. A method that failed
	# keeps its row, with NA estimates, so a failure is a visible gap rather than a
	# missing row; after a fallback a `none` row records what was applied instead.
	na_row=function(m, is_applied, ncell, after) data.frame(
		sampleid=sampleid, method=m, applied=is_applied,
		contamination_mean=NA_real_, contamination_median=NA_real_,
		contamination_min=NA_real_, contamination_max=NA_real_,
		ncell=ncell, counts_before=tot_before,
		counts_after=if (is_applied) after else NA_real_,
		counts_removed_frac=if (is_applied) (tot_before-after)/tot_before else NA_real_,
		stringsAsFactors=FALSE
		)
	rows=lapply(methods, function(m) {
		e=estimates[[m]]
		if (is.null(e)) return(na_row(m, FALSE, NA_integer_, NA_real_))
		data.frame(
			sampleid=sampleid, method=m, applied=(m==applied),
			contamination_mean=mean(e$contamination),
			contamination_median=stats::median(e$contamination),
			contamination_min=min(e$contamination),
			contamination_max=max(e$contamination),
			ncell=length(e$contamination),
			counts_before=tot_before,
			counts_after=ifelse(m==applied, tot_after, NA_real_),
			counts_removed_frac=ifelse(m==applied, (tot_before-tot_after)/tot_before, NA_real_),
			stringsAsFactors=FALSE
			)
		})
	# `method: none` with comparison methods keeps its v0.3.3 table (no `none` row);
	# with none at all, the `none` row is the whole table, as before.
	if (applied=='none' && (method!='none' || !length(rows)))
		rows=c(rows, list(na_row('none', TRUE, ncol(corrected), tot_after)))
	tab=do.call(rbind, rows)

	utils::write.table(tab, file=outcontam, quote=FALSE, sep='\t', row.names=FALSE, col.names=TRUE)

	cat(sprintf('[ambient] %s: method=%s, counts %.0f -> %.0f (%.2f%% removed), %d genes x %d cells\n',
		sampleid, applied, tot_before, tot_after,
		100*(tot_before-tot_after)/tot_before, nrow(corrected), ncol(corrected)))
})
