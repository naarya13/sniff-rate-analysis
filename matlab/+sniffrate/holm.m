function padj = holm(p)
%HOLM Holm-Bonferroni adjusted p-values (family-wise error control).
[ps, order] = sort(p(:));
m = numel(ps);
adj = min(1, cummax((m:-1:1).' .* ps));    % step-down, kept monotonic
padj = zeros(size(p));
padj(order) = adj;
end
