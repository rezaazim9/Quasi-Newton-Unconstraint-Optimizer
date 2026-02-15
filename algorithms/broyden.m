function [x, out] = broyden(problem, x0, userOpts)
% Broyden family with fixed phi with Wolfe linesearch


    opts = getOptions(userOpts);
    if ~isfield(opts,'phi'), opts.phi = 0.5; end
    phi = opts.phi;

    x = x0;
    out = initHistory(x0);

    n = numel(x0);
    H = eye(n);

    [f, g] = problem.fg(x);

    for k = 1:opts.max_iter
        if norm(g) <= opts.tol_grad
            out.status = 'tol_grad';
            out.iter = k-1;
            break;
        end
        if f<=-1e50
            out.status = 'unbounded';
            out.iter = k-1;
            f=-inf;

            break;
        end
        d = -H*g;

        
        [alpha, f_new, g_new] = StrongWolfe(problem, x, f, g, d, opts);
        x_new = x + alpha*d;
        

        s = x_new - x;
        y = g_new - g;

        sty = s.' * y;
        Hy = H*y;
        yHy = y.' * Hy;

        if sty > 1e-18 && yHy > 1e-18
            H_dfp = H + (s*s.')/sty - (Hy*Hy.')/yHy;

            rho = 1/sty;
            V = eye(n) - rho*(s*y.');
            H_bfgs = V*H*V.' + rho*(s*s.');

            H = (1-phi)*H_dfp + phi*H_bfgs;
        else
            H = eye(n);
        end

        out = appendHistory(out, x_new, f_new, g_new, alpha);

        if opts.hist
            fprintf('[Broyden phi=%.2f] k=%d f=%.3e ||g||=%.3e alpha=%.2e\n', phi, k, f_new, norm(g_new), alpha);
            fprintf('x = [ ');
            fprintf('%.7f ', x);
            fprintf(']\n');     
        end

        x = x_new; f = f_new; g = g_new;
        out.iter = k;
    end

    if strcmp(out.status, 'running')
        out.status = 'max_iter';
    end
end
