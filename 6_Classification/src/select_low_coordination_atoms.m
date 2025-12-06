function [selected, target_count] = select_low_coordination_atoms( ...
    coordination, neighbor_rows, is_edge, target_fraction, supplement_max_cn)
% Select interior atoms in ascending CN order, with ties in input order.
% If enabled, the supplement visits low-CN atoms in input order and allows
% up to one previously selected neighbor.

candidates = find(~is_edge);
target_count = round(numel(candidates) * target_fraction);
[~, order] = sort(coordination(candidates));
candidates = candidates(order);

selected = false(size(is_edge));
selected_count = 0;
for index = 1:numel(candidates)
    if selected_count == target_count
        break;
    end
    atom = candidates(index);
    if ~any(selected(neighbor_rows{atom}))
        selected(atom) = true;
        selected_count = selected_count + 1;
    end
end

if selected_count < target_count && ~isempty(supplement_max_cn)
    candidates = find(~is_edge & ~selected & coordination <= supplement_max_cn);
    for index = 1:numel(candidates)
        if selected_count == target_count
            break;
        end
        atom = candidates(index);
        if nnz(selected(neighbor_rows{atom})) <= 1
            selected(atom) = true;
            selected_count = selected_count + 1;
        end
    end
end
end
