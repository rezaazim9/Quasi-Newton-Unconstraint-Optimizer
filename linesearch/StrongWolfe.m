function [alpha, f_new, g_new] = StrongWolfe(problem, x, f0, g0, d, opts)
% Strong Wolfe line search 

c1 = opts.c1;
c2 = opts.c2;

alpha0    = opts.alpha0;
alpha_max = opts.wolfe_alpha_max;
max_iters = opts.wolfe_max_iters;
max_zoom  = opts.wolfe_max_zoom;

gtd0 = g0.' * d;
if gtd0 >= 0
    alpha = 0;
    f_new = f0;
    g_new = g0;
    return;
end

alpha_prev = 0;
f_prev     = f0;

alpha = min(alpha0, alpha_max);

for k = 1:max_iters
    [f_new, g_new] = problem.fg(x + alpha*d);

    if (f_new > f0 + c1*alpha*gtd0) || (k > 1 && f_new >= f_prev)
        [alpha, f_new, g_new] = zoom(problem, x, f0, d, alpha_prev, alpha, f_prev, gtd0, opts, max_zoom);
        return;
    end

    gtd = g_new.' * d;

    if abs(gtd) <= c2*abs(gtd0)
        return;
    end

    if gtd >= 0
        [alpha, f_new, g_new] = zoom(problem, x, f0, d, alpha, alpha_prev, f_new, gtd0, opts, max_zoom);
        return;
    end

    alpha_prev = alpha;
    f_prev     = f_new;
    alpha      = min(2*alpha, alpha_max);
end

end


function [alpha, f_new, g_new] = zoom(problem, x, f0, d, alo, ahi, flo, gtd0, opts, max_zoom)
% Zoom phase for Strong Wolfe


c1 = opts.c1;
c2 = opts.c2;

if ahi == alo
    alpha = alo;
    [f_new, g_new] = problem.fg(x + alpha*d);
    return;
end

for j = 1:max_zoom
    alpha = 0.5*(alo + ahi);
    [f_new, g_new] = problem.fg(x + alpha*d);

    if (f_new > f0 + c1*alpha*gtd0) || (f_new >= flo)
        ahi = alpha;
    else
        gtd = g_new.' * d;

        if abs(gtd) <= c2*abs(gtd0)
            return;
        end

        if gtd*(ahi - alo) >= 0
            ahi = alo;
        end

        alo = alpha;
        flo = f_new;
    end

    if abs(ahi - alo) < 1e-16
        return;
    end
end

end
