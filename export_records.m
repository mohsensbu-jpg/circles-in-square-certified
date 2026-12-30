function export_records(csvFile, selMode, outdir, maxRecords)
% export_records.m  (file name = function name)
% Turns circ_results.csv (written by circ_cert.m) into submission-ready files
% for circles-in-a-square records.
%
%   export_records                                     % circ_results.csv, mode 'env'
%   export_records('circ_results.csv','listed')        % compare with Specht's value for the same n
%   export_records('circ_results.csv','env','out',3)   % TEST: only the first 3 records
%
% selMode 'env'   : record = sE < sEnvelope - tol  (beats best of all listed n' >= n).
%                   Rows with sEnvelope = Inf (Specht lists nothing at n' >= n) are included
%                   too and marked 'new_entry' (first record for that n, not an improvement).
%         'listed': record = sE < sSpecht   - tol  (only n that Specht lists himself)
% Both counts are printed, and the 'env' count is split into improvements + new entries.
%
% Output (in outdir): csq_<n>.txt  ("index x y": centres of circles of radius r in [0,1]^2),
%   submission_summary.csv (n, group, r, side for unit circles, old radius, gain, variant/R/m/d,
%   min_dist_over_2r; old radius and gain are NA for new entries), packomania_records.zip.
% r is shrunk by a relative 1e-11 so double-precision rounding cannot create an overlap;
% the numbers that were actually WRITTEN are read back and re-checked (brute force).
if nargin < 1 || isempty(csvFile),   csvFile = 'circ_results.csv'; end
if nargin < 2 || isempty(selMode),   selMode = 'env'; end
if nargin < 3 || isempty(outdir),    outdir  = 'packomania_submit'; end
if nargin < 4 || isempty(maxRecords), maxRecords = inf; end
tol = 1e-9;  margin = 1e-11;

T = readtable(csvFile);
mEnv = T.sE < T.sEnvelope - tol;               % Inf envelope = no Specht entry -> counts (new entry)
mLst = isfinite(T.sSpecht) & (T.sE < T.sSpecht - tol);
fprintf('rows: %d | env records: %d (improvements %d + new entries %d) | beat listed value: %d\n', ...
    height(T), sum(mEnv), sum(mEnv & isfinite(T.sEnvelope)), sum(mEnv & ~isfinite(T.sEnvelope)), sum(mLst));
if strcmpi(selMode, 'listed'), sel = find(mLst); ref = T.sSpecht;
else,                          sel = find(mEnv); ref = T.sEnvelope; end
sel = sel(1:min(numel(sel), maxRecords));
fprintf('mode=%s: exporting %d records\n', selMode, numel(sel));
if ~exist(outdir, 'dir'), mkdir(outdir); end

fs = fopen(fullfile(outdir, 'submission_summary.csv'), 'w');
fprintf(fs, 'n,group,radius,side_unit_radius,old_radius,rel_gain,variant,R,m,d,min_dist_over_2r\n');
nok = 0;  nimp = 0;  nnew = 0;  bad = {};  thin = [];
for t = 1:numel(sel)
    i = sel(t);  nn = T.n(i);
    [X, Y, s, d] = build_pack(nn, T.variant(i), T.R(i), T.m(i));
    if abs(s - T.sE(i)) > 1e-8 || abs(d - T.d(i)) > 1e-8
        bad(end+1,:) = {nn, 'does not match the CSV (s or d)'}; %#ok<AGROW>
        continue
    end
    r = (1/s) * (1 - margin);
    fn = fullfile(outdir, sprintf('csq_%d.txt', nn));
    fid = fopen(fn, 'w');
    fprintf(fid, '%d %.16f %.16f\n', [(1:nn)' X/s Y/s]');
    fclose(fid);
    M = dlmread(fn, ' ');                       % re-read what was really written
    [ok, msg, dm] = check_unit_square(M(:,2), M(:,3), r, nn);
    if ~ok
        bad(end+1,:) = {nn, msg}; %#ok<AGROW>
        continue
    end
    nok = nok + 1;
    if isfinite(ref(i))
        grp = 'improvement';  oldr = sprintf('%.12f', 1/ref(i));  gain = sprintf('%.3e', r*ref(i) - 1);
        nimp = nimp + 1;
        if r*ref(i) - 1 < 1e-9, thin(end+1) = nn; end %#ok<AGROW>
    else
        grp = 'new_entry';  oldr = 'NA';  gain = 'NA';
        nnew = nnew + 1;
    end
    fprintf(fs, '%d,%s,%.17g,%.12f,%s,%s,%d,%d,%d,%.15f,%.15f\n', nn, grp, r, s, oldr, gain, ...
        T.variant(i), T.R(i), T.m(i), d, dm/(2*r));
    if mod(t, 10) == 0, fprintf('  %d/%d\n', t, numel(sel)); end
end
fclose(fs);
zip(fullfile(outdir, 'packomania_records.zip'), {'csq_*.txt', 'submission_summary.csv'}, outdir);

fprintf('\nexported & verified: %d / %d  (improvements %d, new entries %d)\n', nok, numel(sel), nimp, nnew);
for k = 1:size(bad, 1), fprintf('NOT exported: n=%d  (%s)\n', bad{k,1}, bad{k,2}); end
if ~isempty(thin)
    fprintf('WARNING: gain over the envelope is below 1e-9 (the 1e-11 radius shrink matters) for n = %s\n', mat2str(thin));
end
fprintf('files in %s\n', outdir);
end

function [X, Y, s, d] = build_pack(n, v, R, m)
% same construction as best_rows/build_rows in circ_cert.m
if v == 1, a = m - 1; else, a = m - 0.5; end
q = R - 1;
d = min(max(2*q/sqrt(a^2 + q^2/4), 2), 2*sqrt(3));
h = sqrt(4 - d^2/4);
s = max(2 + a*d, 2 + q*h);
X = zeros(n,1);  Y = zeros(n,1);  c = 0;
for i = 0:R-1
    odd = mod(i, 2);
    cnt = m - (v == 1)*odd;
    for j = 0:cnt-1
        if c == n, break; end
        c = c + 1;
        X(c) = 1 + odd*d/2 + j*d;
        Y(c) = 1 + i*h;
    end
end
if c ~= n, error('pattern holds %d < %d circles', c, n); end
end

function [ok, msg, dm] = check_unit_square(x, y, r, n)
% circles of radius r with centres (x,y): inside [0,1]^2 and pairwise distance >= 2r
ok = false;  dm = NaN;
if numel(x) ~= n, msg = 'wrong number of rows'; return; end
if min([x; y]) < r || max([x; y]) > 1 - r, msg = 'outside the square'; return; end
blk = 400;  dm2 = inf;
for a = 1:blk:n
    b = min(a + blk - 1, n);  c = b - a + 1;
    D = bsxfun(@minus, x(a:b), x(:)').^2 + bsxfun(@minus, y(a:b), y(:)').^2;
    D(sub2ind([c n], 1:c, a:b)) = inf;
    dm2 = min(dm2, min(D(:)));
end
dm = sqrt(dm2);
if dm < 2*r, msg = 'two circles overlap'; return; end
ok = true;  msg = 'ok';
end
