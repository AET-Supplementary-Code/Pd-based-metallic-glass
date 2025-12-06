function [coordinates, volume, coordination, neighbor_rows] = read_voronoi_dat(read_file)
% Read the columns used for classification from the Voronoi table.
% Positive neighbor IDs index the input atom rows. Negative IDs and zero
% represent non-atom neighbors and remain counted in the original CN.

[file_id, message] = fopen(read_file, 'r');
if file_id < 0
    error('AET:InputOpenFailed', 'Cannot open %s. %s', read_file, message);
end
close_file = onCleanup(@() fclose(file_id));
records = textscan(file_id, '%s', 'Delimiter', '\n', 'Whitespace', '', 'CommentStyle', '#');
clear close_file

rows = records{1};
rows = rows(~cellfun('isempty', regexp(rows, '^\s*[0-9]', 'once')));
atom_count = numel(rows);
if atom_count == 0
    error('AET:NoAtoms', 'No atom rows found in %s.', read_file);
end

coordinates = zeros(atom_count, 3);
volume = zeros(atom_count, 1);
coordination = zeros(atom_count, 1);
neighbor_rows = cell(atom_count, 1);

% Columns are id, type, x, y, z, volume, Voronoi index, n5, CN, then
% CN neighbor IDs followed by their face areas.
for row = 1:atom_count
    line = rows{row};
    [values, count, ~, next_index] = sscanf(line, '%*d %*d %f %f %f %f %*s %*d %d', 5);
    if count ~= 5 || values(5) < 0
        error('AET:InvalidAtomRow', 'Invalid fields in atom row %d of %s.', row, read_file);
    end

    coordinates(row, :) = values(1:3)';
    volume(row) = values(4);
    coordination(row) = values(5);
    neighbors = sscanf(line(next_index:end), '%d', coordination(row));
    if numel(neighbors) ~= coordination(row)
        error('AET:InvalidNeighborList', 'Incomplete neighbor list in atom row %d of %s.', ...
            row, read_file);
    end
    neighbor_rows{row} = neighbors(neighbors > 0);
end
end
