function gm = load_ground_motion_ID2433(recordFile, scale)
%LOAD_GROUND_MOTION_ID2433  Read a PEER AT2 record (in g) for the From Workspace block.
%   gm = load_ground_motion_ID2433(recordFile)          scale 1
%   gm = load_ground_motion_ID2433(recordFile, scale)
%
% gm.ag_input is [time_s, acceleration_mm_s2]: zero at t = 0, then the
% original first sample at t = DT, exactly as the intermediate-fidelity
% UniformExcitation series. Both solvers linearly interpolate between the
% same samples. gm.end_time_s is the last time.
%
% The other fields go into each run's summary.json, so a comparison can check
% that the ROM and the reference saw the same input: record, record_name,
% record_sha256, run_tag, scale_factor, record_dt_s, record_npts and
% record_pga_g (unscaled).
%
% Header rules match read_ground_motion in nltha_intermediate_fidelity_id2433.py:
% NGA-West2 ("UNITS OF G", "NPTS=  4000, DT=   .0100 SEC") and the El Centro
% file ("The units are (g)").
arguments
    recordFile {mustBeTextScalar}
    scale (1,1) double {mustBeFinite, mustBePositive} = 1
end
recordFile = char(recordFile);
info = dir(recordFile);
assert(isscalar(info) && ~info.isdir, 'ID2433:RecordFile', ...
    'Ground-motion record not found: %s', recordFile);
recordFile = fullfile(info.folder, info.name);
[~, recordName] = fileparts(recordFile);

text = fileread(recordFile);
[header, headerStart, headerEnd] = regexpi(text, ...
    'NPTS\s*=\s*(\d+)\s*,?\s*DT\s*=\s*([\d.Ee+-]+)', ...
    'tokens', 'start', 'end', 'once');
assert(~isempty(header), 'ID2433:RecordHeader', ...
    '%s: the header must contain NPTS and DT.', recordName);
assert(~isempty(regexpi(text(1:headerStart-1), '\(g\)|units\s+of\s+g\>', 'once')), ...
    'ID2433:RecordUnits', '%s: expected acceleration values in g.', recordName);
npts = str2double(header{1});
dt = str2double(header{2});

% The header line ends with SEC; samples begin on the following line.
lineEnd = find(text(headerEnd+1:end) == newline, 1);
assert(~isempty(lineEnd), 'ID2433:RecordData', '%s: no samples.', recordName);
data = text(headerEnd + lineEnd + 1:end);
endMarker = regexpi(data, '\*\*\*\s*End Data', 'once');
if ~isempty(endMarker), data = data(1:endMarker-1); end
acceleration_g = sscanf(data, '%f');
assert(numel(acceleration_g) == npts && all(isfinite(acceleration_g)), ...
    'ID2433:RecordData', '%s: sample count or values are invalid.', recordName);
assert(npts >= 2 && isfinite(dt) && dt > 0, 'ID2433:RecordData', ...
    '%s: invalid record duration or time step.', recordName);

time = (0:npts)' * dt;
acceleration_mm_s2 = [0; acceleration_g] * 9810 * scale;

fid = fopen(recordFile, 'r');
bytes = fread(fid, Inf, '*uint8');
fclose(fid);
digest = java.security.MessageDigest.getInstance('SHA-256');
sha256 = lower(reshape(dec2hex(typecast(digest.digest(bytes), 'uint8'), 2).', 1, []));

% Folder-name tag shared with run_matched_reference_ID2433.py.
runTag = regexprep(sprintf('%s_scale_%s', recordName, ...
    strrep(sprintf('%g', scale), '.', 'p')), '[^A-Za-z0-9_-]', '_');

gm = struct( ...
    'record', recordFile, ...
    'record_name', recordName, ...
    'record_sha256', sha256, ...
    'run_tag', runTag, ...
    'scale_factor', scale, ...
    'record_dt_s', dt, ...
    'record_npts', npts, ...
    'record_pga_g', max(abs(acceleration_g)), ...
    'ag_input', [time, acceleration_mm_s2], ...
    'end_time_s', time(end));
end
