function write_classified_dump(save_file, atom_data)
% Write the classified model using the original LAMMPS header and precision.

save_file = char(save_file);
if isfolder(save_file)
    error('AET:InvalidOutputPath', 'Expected a dump file path, but %s is a folder.', save_file);
end
output_dir = fileparts(save_file);
if isempty(output_dir)
    output_dir = pwd;
end
temp_file = tempname(output_dir);
remove_temp_file = onCleanup(@() delete_if_exists(temp_file));

[file_id, message] = fopen(temp_file, 'w');
if file_id < 0
    error('AET:OutputOpenFailed', 'Cannot create the output for %s. %s', save_file, message);
end

header = ['ITEM: TIMESTEP\n0\n' ...
    'ITEM: NUMBER OF ATOMS\n%d\n' ...
    'ITEM: BOX BOUNDS pp pp pp\n' ...
    '-100.0 300.0\n-100.0 300.0\n-100.0 300.0\n' ...
    'ITEM: ATOMS id type x y z\n'];
try
    fprintf(file_id, header, size(atom_data, 1));
    fprintf(file_id, '%f %f %f %f %f\n', atom_data');
    [message, write_error] = ferror(file_id);
catch exception
    fclose(file_id);
    rethrow(exception);
end
close_status = fclose(file_id);
if write_error ~= 0 || close_status ~= 0
    error('AET:OutputWriteFailed', 'Cannot finish writing %s. %s', save_file, message);
end

[ok, message] = movefile(temp_file, save_file, 'f');
if ~ok
    error('AET:OutputMoveFailed', 'Cannot save %s. %s', save_file, message);
end
end

function delete_if_exists(file_name)
if isfile(file_name)
    delete(file_name);
end
end
