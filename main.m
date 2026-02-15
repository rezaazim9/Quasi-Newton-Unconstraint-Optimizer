function  main()
% Software for solving unconstaint optimization problems
% with BFGS, DFP, SR1 and Broyden family with fixed phi
root = fileparts(mfilename('fullpath'));
addpath(genpath(root));
rehash;
clc;
fprintf('\n=== MATLAB Optimization Runner (Custom f_x / g_x) ===\n');

folder = input('Enter full folder path containing f_x.m and g_x.m:\n> ', 's');

if ~isfolder(folder)
    error('Not a valid folder: %s', folder);
end

addpath(folder);
rehash;

if exist('f_x','file') ~= 2
    error('Could not find f_x.m in: %s', folder);
end
if exist('g_x','file') ~= 2
    error('Could not find g_x.m in: %s', folder);
end

f_user = @f_x;
g_user = @g_x;
n = input('\nEnter dimension n\n> ');

x0 = input('\nEnter initial point x0 as a vector (press Enter for zeros):\n> ');
if isempty(x0)
    x0 = zeros(n,1);
else
    x0 = x0(:);
    if length(x0) ~= n
        error('Dimension mismatch: x0 must have length %d.', n);
    end
end

opts = struct();
opts.max_iter  = ask_num('Maximum iterations [500]: ', 500);
opts.tol_grad  = ask_num('Gradient tolerance [1e-6]: ', 1e-6);
opts.alpha0    = ask_num('Initial step alpha0 [1.0]: ', 1.0);
opts.c1     = 1e-4;
opts.c2     = 0.9;
opts.max_ls = 20;
fprintf('\nWolfe line-search parameters (current):\n');
fprintf('  c1     = %.1e\n', opts.c1);
fprintf('  c2     = %.2f\n', opts.c2);
fprintf('  max_ls = %d\n', opts.max_ls);
tmp = input('Change Wolfe parameters? (1 = yes, 0 = no) [0]: ', 's');
change_wolfe = false;
if ~isempty(tmp)
    v = str2double(tmp);
    if ~ismember(v, [0 1])
        error('Please enter 1 (yes) or 0 (no).');
    end
    change_wolfe = logical(v);
end

if change_wolfe
    fprintf('\nEnter custom Wolfe parameters:\n');

    tmp = input('  Armijo parameter c1 [1e-4]: ', 's');
    if ~isempty(tmp)
        opts.c1 = str2double(tmp);
        if isnan(opts.c1) || opts.c1 <= 0 || opts.c1 >= 1
            error('c1 must be in (0,1).');
        end
    end

    tmp = input('  Curvature parameter c2 [0.9]: ', 's');
    if ~isempty(tmp)
        opts.c2 = str2double(tmp);
        if isnan(opts.c2) || opts.c2 <= opts.c1 || opts.c2 >= 1
            error('c2 must satisfy c1 < c2 < 1.');
        end
    end

    tmp = input('  Max line-search iterations [20]: ', 's');
    if ~isempty(tmp)
        opts.max_ls = str2double(tmp);
        if isnan(opts.max_ls) || opts.max_ls <= 0
            error('max_ls must be a positive integer.');
        end
    end
end

tmp = input('Show history? (0 = no, 1 = yes) [0]: ', 's');
if isempty(tmp)
    opts.hist = false;
else
    v = str2double(tmp);
    if ~ismember(v, [0 1])
        error('Choice must be 0 or 1.');
    end
    opts.hist = logical(v);
end

fprintf('  1) BFGS\n');
fprintf('  2) DFP\n'); 
fprintf('  3) SR1\n');
fprintf('  4) Broyden (fixed phi)\n');
fprintf('\nChoose method:\n');
m = [];
while isempty(m) || ~ismember(m, 1:4)
    m = input('Enter number [1-4]: ');
end


problem.fg = @(x) deal(f_user(x), g_user(x));


tStart = tic;
switch m
    case 1
        [x, info] = bfgs(problem, x0, opts);
        methodName = 'BFGS';

    case 2
        [x, info] = dfp(problem, x0, opts);
        methodName = 'DFP';

    case 3
        [x, info] = sr1(problem, x0, opts);
        methodName = 'SR1';

    case 4
        opts.phi = ask_num('phi [0.5]: ', 0.5);
        [x, info] = broyden(problem, x0, opts);
        methodName = 'Broyden';

    otherwise
        error('Invalid method selection. Please choose 1-4.');
end
elapsed = toc(tStart);


[f_final, grad_norm_final] = extract_final_stats(info, problem, x);

if strcmpi(info.status,'unbounded')
    fprintf('\n===== Result =====\n');
    fprintf('Status           : Probably Unbounded\n');
    fprintf('Time (sec)       : %.3f\n', elapsed);
    return;
end
fprintf('\n===== Result =====\n');
fprintf('Method           : %s\n', methodName);

if isfield(info,'status')
    fprintf('Status           : %s\n', info.status);
end
if isfield(info,'iter')
    fprintf('Iterations       : %d\n', info.iter);
end

fprintf('f(x*)            : %.16e\n', f_final);
fprintf('||grad f(x*)||   : %.6e\n', grad_norm_final);
fprintf('Time (sec)       : %.3f\n', elapsed);

fprintf('x* = [ ');
fprintf('%.10f, ', x(1:end-1));
fprintf('%.10f ]\n', x(end));

end


function val = ask_num(prompt, defaultVal)

tmp = input(prompt, 's');
if isempty(tmp)
    val = defaultVal;
else
    val = str2double(tmp);
    if isnan(val)
        error('Invalid numeric input: "%s"', tmp);
    end
end
end

function [f_final, grad_norm_final] = extract_final_stats(info, problem, x)

if isstruct(info) && isfield(info,'f_hist') && ~isempty(info.f_hist)
    f_final = info.f_hist(end);
else
    [f_final, ~] = problem.fg(x);
end

if isstruct(info) && isfield(info,'grad_norm_hist') && ~isempty(info.grad_norm_hist)
    grad_norm_final = info.grad_norm_hist(end);
else
    [~, g_final] = problem.fg(x);
    grad_norm_final = norm(g_final);
end
end
