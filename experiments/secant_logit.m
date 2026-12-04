function points = secant_logit(f, x0, target, tol, maxit, slope0)
%SECANT_LOGIT Secant search for the argument at which f(x) = target.
%   POINTS = SECANT_LOGIT(F,X0,TARGET,TOL,MAXIT,SLOPE0) evaluates the probability
%   F(x) at X0 and then at points found by a secant step on logit(F), until
%   |F(x)-TARGET| <= TOL or MAXIT evaluations were made. SLOPE0 is the first guess of
%   d logit(F)/dx (per dB). Steps are limited to 4 dB. POINTS is a two-column
%   matrix [x, F(x)], one row per evaluation, in the order of evaluation.

    points = zeros(0,2);
    x = x0;
    for iteration = 1:maxit
        y = f(x);
        points(end+1,:) = [x, y]; %#ok<AGROW>
        if abs(y - target) <= tol
            break
        end
        if size(points,1) == 1
            slope = slope0;
        else
            x1 = points(end-1,1);
            y1 = points(end-1,2);
            x2 = points(end,1);
            y2 = points(end,2);
            if x2 ~= x1
                slope = (lgt(y2) - lgt(y1))/(x2 - x1);
            else
                slope = slope0;
            end
            if ~isfinite(slope) || slope < 0.05
                slope = slope0;
            end
        end
        step = (lgt(target) - lgt(y))/slope;
        x = x + min(max(step,-4),4);
    end
end

function value = lgt(p)
    p = min(max(p,1e-6),1 - 1e-6);
    value = log(p./(1 - p));
end
