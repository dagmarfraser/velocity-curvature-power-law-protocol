function test_option5_derivatives_v001(previousFile)
% test_option5_derivatives_v001  Option 5 of differentiateKinematicsEBR against exact derivatives.
%
% Option 5 is the method of Lacquaniti et al. (1983). Up to and including
% v1.0.1 its 5-point formula had its sign reversed, so velocity and jerk
% pointed backwards.
%
%   Part 1: an ellipse with exactly known derivatives, option 5 without
%           smoothing (cut-off 1e6 Hz) and with the paper's 50 Hz cut-off.
%           Each derivative is compared with the true one along its own
%           direction: 1 = right, -1 = right size but reversed.
%           Interior samples only: near the ends the filter is still settling and
%           the derivatives use simpler formulas.
%   Part 2: only if previousFile is given. Every other option must return
%           exactly the same numbers as that older copy of the function.
%
% Usage:  test_option5_derivatives_v001
%         test_option5_derivatives_v001('path/to/older/differentiateKinematicsEBR.m')
%
% Stops with an error if anything fails. Synthetic data only.

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'functions'));
fprintf('=== test_option5_derivatives_v001 ===\nTesting %s\n\n', which('differentiateKinematicsEBR'));

%% Settings
OTHER_OPTIONS = {1, [2 10 1]; 2, [2 10 1]; 3, [2 10 1]; 4, [4 17 1]; 6, [4 17]; 7, [4 10]};
EDGE    = 20;                 % samples left out at each end: the filter settles over the first 14 or so (jerk, 240 Hz)
CUTOFFS = [1e6 50];           % Hz: no smoothing, then as in the paper
TOLS    = [1e-4 0.02];        % the 50 Hz filter itself takes a little off the size
NAMES   = ["velocity" "acceleration" "jerk"];
failed  = 0;

%% Part 1: sign and size
fprintf('Part 1: ratio to the exact derivative (should be 1)\n');
for fs = [100 240]
    [x, y, trueX, trueY] = ellipse(5 * fs, fs);
    in = EDGE+1:numel(x)-EDGE;
    for c = 1:numel(CUTOFFS)
        [dx, dy] = differentiateKinematicsEBR(x, y, 5, [0 CUTOFFS(c) 0], fs);
        for q = 1:3
            tx = trueX(in, q);  ty = trueY(in, q);
            ratio = (dx(in, q+1) .* tx + dy(in, q+1) .* ty) ./ (tx.^2 + ty.^2);
            ok = all(abs(ratio - 1) < TOLS(c));
            failed = failed + ~ok;
            fprintf('  %3d Hz, cut-off %7g Hz, %-12s  %8.5f to %8.5f   %s\n', ...
                fs, CUTOFFS(c), NAMES(q), min(ratio), max(ratio), verdict(ok));
        end
    end
end

%% Part 2: the other options are unchanged
if nargin < 1
    fprintf('\nPart 2: not run (no older copy given)\n');
else
    fprintf('\nPart 2: other options, bit for bit against %s\n', previousFile);
    tmp = tempname;  mkdir(fullfile(tmp, '+previous'));
    copyfile(previousFile, fullfile(tmp, '+previous', 'differentiateKinematicsEBR.m'));
    addpath(tmp);
    tidy = onCleanup(@() removeTemp(tmp));
    rng(1, 'twister');
    for fs = [100 240]
        [x, y] = ellipse(5 * fs, fs);
        x = x + 0.05 * randn(size(x));  y = y + 0.05 * randn(size(y));
        for k = 1:size(OTHER_OPTIONS, 1)
            args = {x, y, OTHER_OPTIONS{k, 1}, OTHER_OPTIONS{k, 2}, fs};
            [ax, ay] = differentiateKinematicsEBR(args{:});
            [bx, by] = previous.differentiateKinematicsEBR(args{:});
            ok = isequaln(ax, bx) && isequaln(ay, by);
            failed = failed + ~ok;
            fprintf('  %3d Hz, option %d  %s\n', fs, OTHER_OPTIONS{k, 1}, verdict(ok));
        end
    end
end

fprintf('\n');
if failed > 0
    error('test_option5_derivatives_v001:failed', '%d check(s) failed', failed);
end
fprintf('PASS: all checks\n');
end

function [x, y, dx, dy] = ellipse(n, fs)
% 60 x 25 mm ellipse at 0.8 cycles/s. Columns of dx, dy: exact velocity, acceleration, jerk.
w = 2 * pi * 0.8;  p = w * (0:n-1)' / fs + 0.7;  A = 60;  B = 25;
x = A * cos(p);    dx = [-A*w*sin(p), -A*w^2*cos(p),  A*w^3*sin(p)];
y = B * sin(p);    dy = [ B*w*cos(p), -B*w^2*sin(p), -B*w^3*cos(p)];
end

function removeTemp(tmp)
rmpath(tmp);  rmdir(tmp, 's');
end

function s = verdict(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end
