function clusters = connect_mro_motifs(xyz, types, indices, neighbor_rows, motifs, solute_type)
% Join solute-centered motifs sharing at least one atom, as in the legacy script.
count = size(xyz,1);
assert(size(indices,1) == count, 'Voronoi index and coordinate lengths differ.');
motif_rows = find(types == solute_type & ismember(indices, motifs, 'rows'));
assert(~isempty(motif_rows), 'None of the four solute-centered Voronoi motifs were found.');

members = cell(numel(motif_rows),1);
for i = 1:numel(motif_rows)
    center = motif_rows(i);
    candidates = double(neighbor_rows{center}(:));
    d2 = sum((xyz(candidates,:) - xyz(center,:)).^2,2);
    [~, order] = sort(d2);
    limit = min(numel(candidates), sum(indices(center,:)));
    selected = candidates(order(1:limit));
    members{i} = unique([center; selected]);
end

% Each column lists the atoms in one motif. A nonzero off-diagonal entry
% of membership' * membership indicates contact through shared atoms.
motif_columns = repelem((1:numel(motif_rows))', cellfun(@numel, members));
membership = sparse(vertcat(members{:}), motif_columns, 1, count, numel(motif_rows));
shared = spones(triu(membership.' * membership, 1));
component = conncomp(graph(shared, 'upper'));
clusters = repmat(struct('atom_rows', [], 'center_rows', [], 'atom_count', 0, ...
    'solute_count', 0, 'motif_count', 0), max(component), 1);
for i = 1:numel(clusters)
    in_component = find(component(:) == i);
    rows = unique(vertcat(members{in_component}));
    clusters(i).atom_rows = rows;
    clusters(i).center_rows = motif_rows(in_component);
    clusters(i).atom_count = numel(rows);
    clusters(i).solute_count = nnz(types(rows) == solute_type);
    clusters(i).motif_count = numel(in_component);
end
[~, largest_first] = sort([clusters.atom_count], 'descend');
clusters = clusters(largest_first);
end
