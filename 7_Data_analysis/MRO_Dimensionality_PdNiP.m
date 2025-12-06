%% Three-dimensional MRO mass-radius scaling for PdNiP
addpath('src/')
Path = './Input/PdNiP/';
%% Input files and formats
model_file = fullfile([Path 'Final_atomic_model_PdNiP.mat']);
type_file = fullfile([Path 'Final_atomtype_PdNiP.mat']);

voronoi_file = fullfile([Path 'PdNiP_Voronoi.dat']);

model = importdata(model_file);
types = importdata(type_file);
[fid, message] = fopen(voronoi_file,'r');
voronoi_data = textscan(fid,'%d %d %f %f %f %*f %s %*d %d %[^\r\n]', 'Delimiter',{' ', '\t'},'MultipleDelimsAsOne',true, 'CommentStyle','#','ReturnOnError',false);
fclose(fid);

%% Analysis parameters
radii = 10:20;         % Sphere radii in angstroms.
min_solute_atoms = 20; % Keep domains with more than this many solute atoms.

result = analyze_mro_sample(model,types,voronoi_data,'PdNiP', ...
    radii,min_solute_atoms,voronoi_file);
save_mro_results(result,'./Output');
