function circ_cert(estFun)
% circ_cert.m  (file name = function name)
% Certified baseline for n unit-radius circles in a square of side s.
% Every E-number comes from explicit coordinates (stretched hexagonal rows);
% lower bound = Oler (1961, rigorous). Needs radius.txt (Specht) in this folder.
%   circ_cert                                 baseline vs Specht + certificates
%   circ_cert(@(n) arrayfun(@myHybrid, n))    also tests your estimator myHybrid(n)
% To add your own pattern: write [s,X,Y] = my_pattern(n) and call
%   verify_pack(X, Y, s, 1e-9, true)  before counting anything as a record.
if nargin < 1, estFun = []; end
n1 = 1025; n2 = 10000; tol = 1e-9;
nv = (n1:n2)';  N = numel(nv);

% ---- Specht: s = 1/r ; envelope env(n) = min over listed n' >= n (delete circles)
[nS, sS] = read_specht('radius.txt');
fprintf('Specht rows: %d  (n=%d..%d)\n', numel(nS), min(nS), max(nS));
sFull = inf(n2, 1);
inr = nS <= n2;
sFull(nS(inr)) = sS(inr);
env = sFull;
for n = n2-1:-1:1
    env(n) = min(env(n), env(n+1));
end

% ---- E: best certified pattern for every n
sE = zeros(N,1);  P = zeros(N,4);
fprintf('scan n=%d..%d\n', n1, n2);
for i = 1:N
    [sE(i), P(i,:)] = best_rows(nv(i));
    if mod(i, ceil(N/20)) == 0, fprintf('  %3d%%\n', round(100*i/N)); end
end
sO = oler(nv);  sG = 2*ceil(sqrt(nv));  sD = sFull(nv);  sV = env(nv);
lst = isfinite(sD);  unl = isfinite(sV) & ~lst;

fprintf('\n=== n=%d..%d (%d values); Specht lists %d ===\n', n1, n2, N, sum(lst));
fprintf('E < grid         : %d / %d, mean gain %.4f\n', sum(sE < sG - tol), N, mean(sG - sE));
fprintf('E - Oler (>= 0)  : min %.4f  mean %.4f  max %.4f\n', min(sE-sO), mean(sE-sO), max(sE-sO));
cmp_report('listed   vs Specht  ', sE(lst), sD(lst), tol);
cmp_report('listed   vs envelope', sE(lst), sV(lst), tol);
cmp_report('unlisted vs envelope', sE(unl), sV(unl), tol);

if ~isempty(estFun)
    se = estFun(nv);  se = se(:);
    fprintf('\nestimator: below Oler (impossible) %d | below E (needs coordinates) %d | below envelope %d  of %d\n', ...
        sum(se < sO - tol), sum(se < sE - tol), sum(se < sV - tol), N);
end

% ---- certificates for the sample n (brute force O(n^2) + Delaunay)
fprintf('\n=== certificates (tol %g) ===\n', tol);
vn = 'AB';  tf = {'FAIL', 'PASS'};
for q = [1026 1037 1033 9990]
    [s, p] = best_rows(q);
    [X, Y] = build_rows(q, p);
    [dm, good, box] = verify_pack(X, Y, s, tol, true);
    dd = mindist_del(X, Y);
    fprintf('n=%5d %s R=%3d m=%3d d=%.6f | s=%.6f box=%.6f | dmin=%.12f del=%.12f %s | Oler=%.4f gap=%.4f grid=%d\n', ...
        q, vn(p(1)), p(2), p(3), p(4), s, box, dm, dd, tf{good+1}, oler(q), s-oler(q), 2*ceil(sqrt(q)));
    dlmwrite(sprintf('circ_cert_n%d.csv', q), [X Y], 'precision', 15);
end

% ---- every claimed improvement over the envelope must pass the coordinate check
cand = find(sE < sV - tol);
npass = 0;  bad = [];
for t = 1:numel(cand)
    q = nv(cand(t));
    [X, Y] = build_rows(q, P(cand(t),:));
    [~, good] = verify_pack(X, Y, sE(cand(t)), tol, false);
    if good, npass = npass + 1; else bad(end+1) = q; end %#ok<AGROW>
    if mod(t, max(1, ceil(numel(cand)/10))) == 0, fprintf('  verify %3d%%\n', round(100*t/numel(cand))); end
end
fprintf('improvements over envelope: %d claimed, %d verified by coordinates\n', numel(cand), npass);
if ~isempty(bad), fprintf('FAILED n: %s\n', mat2str(bad)); end

% ---- results table
fid = fopen('circ_results.csv', 'w');
fprintf(fid, 'n,sE,variant,R,m,d,sOler,sGrid,sSpecht,sEnvelope\n');
for i = 1:N
    fprintf(fid, '%d,%.12f,%d,%d,%d,%.12f,%.12f,%d,%.12f,%.12f\n', nv(i), sE(i), P(i,1), P(i,2), P(i,3), P(i,4), sO(i), sG(i), sD(i), sV(i));
end
fclose(fid);
fprintf('\nsaved circ_results.csv and circ_cert_n*.csv\n');
end

function [s, p] = best_rows(n)
% stretched hex rows: column spacing d in [2, 2*sqrt(3)], row spacing h = sqrt(4 - d^2/4)
% variant 1: rows alternate m, m-1 circles (capacity R*m - floor(R/2))
% variant 2: all rows m circles, odd rows shifted by d/2 (capacity R*m)
% s = max(width, height), width = 2 + a*d, height = 2 + (R-1)*h
mm = (2:ceil(1.7*sqrt(n))+3)';
s = inf;  p = [0 0 0 0];
for v = 1:2
    if v == 1
        a = mm - 1;
        t = floor(n ./ (2*mm-1));
        r = n - t.*(2*mm-1);
        R = 2*t + (r > 0) + (r > mm);
    else
        a = mm - 0.5;
        R = ceil(n ./ mm);
    end
    R = max(R, 2);
    q = R - 1;
    d = min(max(2*q ./ sqrt(a.^2 + q.^2/4), 2), 2*sqrt(3));
    S = max(2 + a.*d, 2 + q.*sqrt(4 - d.^2/4));
    [sv, j] = min(S);
    if sv < s, s = sv; p = [v R(j) mm(j) d(j)]; end
end
end

function [X, Y] = build_rows(n, p)
v = p(1);  R = p(2);  m = p(3);  d = p(4);
h = sqrt(4 - d^2/4);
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

function s = oler(n)
% rigorous lower bound: n <= L^2/(2*sqrt(3)) + L + 1 with L = s-2 (Oler 1961)
r3 = sqrt(3);
s = 2 + r3*(sqrt(1 + 2*(n-1)/r3) - 1);
end

function [dm, good, box] = verify_pack(X, Y, s, tol, brute)
% good = all centres in [1, s-1]^2 and all pair distances >= 2 (up to tol)
if brute
    n = numel(X);  blk = 400;  dm2 = inf;
    for a = 1:blk:n
        b = min(a+blk-1, n);  c = b - a + 1;
        D = bsxfun(@minus, X(a:b), X(:)').^2 + bsxfun(@minus, Y(a:b), Y(:)').^2;
        D(sub2ind([c n], 1:c, a:b)) = inf;
        dm2 = min(dm2, min(D(:)));
    end
    dm = sqrt(dm2);
else
    dm = mindist_del(X, Y);
end
box = max(max(X), max(Y)) + 1;
good = min(min(X), min(Y)) >= 1 - tol && box <= s + tol && dm >= 2 - tol;
end

function dm = mindist_del(X, Y)
% the closest pair is always a Delaunay edge
T = delaunay(X, Y);
E = [T(:,[1 2]); T(:,[2 3]); T(:,[1 3])];
dm = min(hypot(X(E(:,1)) - X(E(:,2)), Y(E(:,1)) - Y(E(:,2))));
end

function cmp_report(tag, a, b, tol)
if isempty(a), fprintf('%s: none\n', tag); return; end
fprintf('%s: E better %d | tie %d | Specht better %d | mean(E-Specht) %.4f  (N=%d)\n', ...
    tag, sum(a < b - tol), sum(abs(a-b) <= tol), sum(a > b + tol), mean(a-b), numel(a));
end

function [nS, sS] = read_specht(fn)
if ~exist(fn, 'file')
    try
        websave(fn, 'https://www.packomania.com/csq/txt/radius.txt');
    catch
        error('put radius.txt (Specht) in the current folder');
    end
end
txt = fileread(fn);
tok = regexp(txt, '[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?', 'match');
v = str2double(tok(:));
v = v(1:2*floor(numel(v)/2));
nS = v(1:2:end);  rS = v(2:2:end);
good = nS == round(nS) & nS >= 2 & rS > 0 & rS < 0.5;
if ~all(good), warning('%d rows of radius.txt look malformed and were skipped', sum(~good)); end
nS = nS(good);  sS = 1 ./ rS(good);
end
