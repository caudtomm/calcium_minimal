function names = bpi_metricNames()
%BPI_METRICNAMES  Similarity metrics available in frameQC.
%   All metrics are oriented so that HIGHER = MORE SIMILAR.
%
%   'pearson'          Pearson correlation of the vectorised frames.
%                      Insensitive to global gain/offset changes.
%   'cosine'           Cosine similarity of the raw (non-centred) frames.
%   'spearman'         Spearman rank correlation (tie-averaged ranks);
%                      robust to saturated / outlier pixels.
%   'neg_euclidean'    Negative RMS pixel difference, -sqrt(mean((a-b).^2)).
%                      Sensitive to brightness changes as well as motion.
%   'gradient_pearson' Pearson correlation of the spatial gradient magnitude
%                      images (after optional Gaussian blur). Driven by
%                      edges/structure, so it is especially sensitive to
%                      motion, blur and z-drift while ignoring global
%                      brightness fluctuations.
names = {'pearson', 'cosine', 'spearman', 'neg_euclidean', 'gradient_pearson'};
end
