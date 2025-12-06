%% PdSi atom classification
% Classify PdSi atoms from a Voronoi .dat file and write a LAMMPS dump.

%% Set paths and classification parameters
addpath('./src')
data_dir = './Input/PdSi/';
iter_num = 1;
read_file = fullfile(data_dir, sprintf('PdSi_iter%d_1.dat', iter_num));
save_file = fullfile(data_dir, sprintf('PdSi_iter%d.dump', iter_num));

edge_volume_limit = 100;
type2_fraction = 0.18;
supplement_max_cn = 11;

%% Read the Voronoi table and select type 2 atoms
addpath(fullfile(fileparts(mfilename('fullpath')), 'src'));
[coordinates, volume, coordination, neighbor_rows] = read_voronoi_dat(read_file);
is_edge = volume > edge_volume_limit;
[is_type2, target_count] = select_low_coordination_atoms( ...
    coordination, neighbor_rows, is_edge, type2_fraction, supplement_max_cn);

atom_type = ones(size(coordination));
atom_type(is_type2) = 2;
atom_type(is_edge) = 3;

%% Save the classified atomic model
% Columns are [id type x y z]. Type 3 marks edge atoms.
atom_data = [(1:numel(atom_type))', atom_type, coordinates];
write_classified_dump(save_file, atom_data);
fprintf('PdSi atoms\n  Type 1 = %d, type 2 = %d (target %d), edge = %d\n', ...
    nnz(atom_type == 1), nnz(is_type2), target_count, nnz(is_edge));
fprintf('Saved %s\n', save_file);
