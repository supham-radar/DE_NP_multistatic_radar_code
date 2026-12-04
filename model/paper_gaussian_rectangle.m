function [probability,errorIndicator] = paper_gaussian_rectangle(bound,R,points,shifts)
%PAPER_GAUSSIAN_RECTANGLE Shifted Sobol integration of a Gaussian upper orthant.
%   Evaluate Pr(Z<=bound) by sequential conditional integration. ROWS of
%   SHIFTS provide the independent uniform shifts of the Sobol net.

    bound = bound(:);
    if any(bound == -Inf)
        probability = 0;
        errorIndicator = 0;
        return;
    end
    active = bound < Inf;
    bound = bound(active);
    R = R(active,active);
    n = numel(bound);
    if n <= 1
        probability = prod(normal_cdf(bound));
        errorIndicator = 0;
        return;
    end

    [bound,L] = ordered_cholesky(bound,R);
    shifts = shifts(:,1:n-1);
    count = size(points,1);
    trials = size(shifts,1);
    % Process all random shifts together. A column of the reshaped array
    % belongs to one shift and a row belongs to one point of the Sobol net.
    u = mod(reshape(points(:,1:n-1),count,1,n-1) + ...
        reshape(shifts,1,trials,n-1),1);
    u = reshape(u,count*trials,n-1);
    z = zeros(count*trials,n-1);
    weights = ones(count*trials,1);
    for i = 1:n
        conditionalMean = z(:,1:i-1)*L(i,1:i-1).';
        p = normal_cdf((bound(i)-conditionalMean)/L(i,i));
        weights = weights.*p;
        if i < n
            pTruncated = min(max(u(:,i).*p,realmin),1-eps/2);
            z(:,i) = -sqrt(2)*erfcinv(2*pTruncated);
        end
    end
    replicate = mean(reshape(weights,count,trials),1);
    probability = mean(replicate);
    % Use three standard errors across shifts as a numerical indicator.
    errorIndicator = 3*std(replicate,0,2)/sqrt(trials) + 8*n*eps*probability;
end

function [bound,L] = ordered_cholesky(bound,R)
    % Prioritize the most restrictive approximate conditional Gaussian cut.
    n = numel(bound);
    L = zeros(n);
    representative = zeros(n,1);
    for k = 1:n
        tail = k:n;
        variance = diag(R(tail,tail));
        if any(variance <= 0)
            error('paper_gaussian_rectangle:Covariance','R must be positive definite.');
        end
        meanConditional = L(tail,1:k-1)*representative(1:k-1);
        standardized = (bound(tail)-meanConditional)./sqrt(variance);
        [smallest,relative] = min(standardized);
        selected = k+relative-1;
        if selected ~= k
            swap = [k selected];
            R(swap,:) = R(fliplr(swap),:);
            R(:,swap) = R(:,fliplr(swap));
            bound(swap) = bound(fliplr(swap));
            L(swap,1:k-1) = L(fliplr(swap),1:k-1);
        end
        L(tail,k) = R(tail,k)/sqrt(R(k,k));
        R(tail,tail) = R(tail,tail)-L(tail,k)*L(tail,k).';
        representative(k) = -sqrt(2/pi)/erfcx(-smallest/sqrt(2));
    end
end

function p = normal_cdf(z)
    p = 0.5*erfc(-z/sqrt(2));
end
