function varargout = fusion(action, varargin)
%FUSION Gaussian word probabilities and randomized NP fusion.
%   F = fusion('prepare', R0, R1, 'G1' or 'G2', options)
%   m = fusion('mass', F, p, h)        h=0 or h=1
%   [m0,m1] = fusion('pair', F, p0, p1)
%   PD = fusion('score', F, p0, p1, alpha)
%   [PD,delta,PFA] = fusion('np', m0, m1, alpha)
%   m = fusion('gh', p, R, order)
%
% A probability matrix has one row per candidate and one column per
% station. Word columns are in binary order, with station 1 the high bit.
% F.words is a logical word-by-station matrix. F.counts is a row vector.

    switch lower(action)
        case 'prepare'
            varargout{1} = prepare_model(varargin{:});
        case 'mass'
            varargout{1} = word_mass(varargin{:});
        case 'pair'
            [varargout{1}, varargout{2}] = word_pair(varargin{:});
        case 'score'
            [F, p0, p1, alpha] = deal(varargin{:});
            [m0,m1] = word_pair(F, p0, p1);
            varargout{1} = np_fit(m0, m1, alpha);
        case 'np'
            [varargout{1:nargout}] = np_fit(varargin{:});
        case 'gh'
            [p, R, order] = deal(varargin{:});
            R = check_correlation(R);
            kernel = make_gh(R, order);
            varargout{1} = unstratified_mass(check_margins(p, size(R,1)), kernel);
        otherwise
            error('fusion:UnknownAction', 'Unknown fusion action: %s.', action);
    end
end

function F = prepare_model(R0, R1, structure, options)
    if nargin < 4 || isempty(options)
        options = struct();
    end
    R0 = check_correlation(R0);
    R1 = check_correlation(R1);
    if ~isequal(size(R0), size(R1))
        error('fusion:DimensionMismatch', 'R0 and R1 must have the same size.');
    end
    F.n = size(R0,1);
    F.structure = upper(char(structure));
    F.R0 = R0;
    F.R1 = R1;
    F.words = logical(rem(floor((0:2^F.n-1).' ./ 2.^(F.n-1:-1:0)), 2));
    F.counts = sum(F.words,2).';
    switch F.structure
        case 'G1'
            order = get_option(options, 'gh_order', 128);
            F.H0 = make_gh(R0, order);
            F.H1 = make_gh(R1, order);
        case 'G2'
            nullPower = get_option(options, 'null_power', 10);
            signalPower = get_option(options, 'signal_power', 11);
            seed = get_option(options, 'screening_seed', 671);
            if F.n == 10
                defaultKernel = 'fast';
            else
                defaultKernel = 'legacy';
            end
            kernelName = get_option(options, 'kernel', defaultKernel);
            validateattributes(seed, {'numeric'}, ...
                {'scalar','real','finite','integer','>=',0,'<',2^32-1});
            if ~any(strcmp(kernelName, {'fast','legacy'}))
                error('fusion:Kernel', 'Use the fast or legacy G2 kernel.');
            end
            F.H0 = make_rb(R0, nullPower, seed, true, ...
                get_option(options,'null_uniform',[]), strcmp(kernelName,'fast'));
            if get_option(options, 'replicate_null', false)
                secondSeed = mod(seed + 578, 2^32);
                F.H0_second = make_rb(R0, nullPower, secondSeed, true, ...
                    [], strcmp(kernelName,'fast'));
            end
            F.H1 = make_rb(R1, signalPower, seed+1, false, ...
                get_option(options,'signal_uniform',[]), strcmp(kernelName,'fast'));
        otherwise
            error('fusion:Structure', 'Use structure G1 or G2.');
    end
end

function [m0,m1] = word_pair(F, p0, p1)
    m0 = word_mass(F, p0, 0);
    m1 = word_mass(F, p1, 1);
    if size(m0,1) ~= size(m1,1)
        error('fusion:CandidateCount', 'p0 and p1 must match by candidate.');
    end
end

function m = word_mass(F, p, hypothesis)
    validateattributes(hypothesis, {'numeric'}, {'scalar','integer','>=',0,'<=',1});
    p = check_margins(p, F.n);
    if hypothesis == 1
        m = unstratified_mass(p, F.H1);
    elseif strcmp(F.structure, 'G1')
        m = unstratified_mass(p, F.H0);
    else
        m = stratified_mass(p, F.H0, F.words);
        if isfield(F, 'H0_second')
            m = (m + stratified_mass(p, F.H0_second, F.words)) / 2;
        end
    end
end

function kernel = make_gh(R, order)
    % Positive equicorrelation has an exact common-normal factor and an
    % independent normal residual with equal variance at every station.
    validateattributes(order, {'numeric'}, {'scalar','integer','>=',1});
    n = size(R,1);
    rho = R(1,min(2,n));
    if n == 1
        rho = 0;
    end
    if rho < 0 || max(max(abs(R - ((1-rho)*eye(n) + rho)))) > 1e-13
        error('fusion:Equicorrelation', ...
            'Gauss-Hermite requires nonnegative equicorrelation.');
    end
    if rho == 0
        kernel.latent = zeros(1,n);
        kernel.weights = 1;
    else
        [nodes, weights] = standard_normal_rule(order);
        kernel.latent = repmat(sqrt(rho) * nodes, 1,n);
        kernel.weights = weights;
    end
    kernel.sd = sqrt(1-rho);
    kernel.use_table = false;
end

function [nodes, weights] = standard_normal_rule(order)
    persistent orders nodeCache weightCache
    if isempty(orders)
        orders = [];
        nodeCache = {};
        weightCache = {};
    end
    existing = find(orders == order, 1);
    if ~isempty(existing)
        nodes = nodeCache{existing};
        weights = weightCache{existing};
        return;
    end
    if order == 1
        nodes = 0;
        weights = 1;
    else
        offDiagonal = sqrt(1:order-1);
        jacobi = diag(offDiagonal,1) + diag(offDiagonal,-1);
        [vectors, values] = eig(jacobi);
        [nodes, sequence] = sort(diag(values));
        weights = vectors(1,sequence).'.^2;
        weights = weights ./ sum(weights);
    end
    orders(end+1) = order;
    nodeCache{end+1} = nodes;
    weightCache{end+1} = weights;
end

function kernel = make_rb(R, power, seed, stratified, u, useTable)
    validateattributes(power, {'numeric'}, {'scalar','integer','>=',1,'<=',20});
    n = size(R,1);
    count = 2^power;
    if isempty(u)
        u = paper_search_sobol(count, n+1, seed);
        if isempty(u)
            % A seeded shift keeps integration draws separate from optimizer RNG.
            u = paper_sobol_points(count, n+1);
            priorState = rng;
            restore = onCleanup(@() rng(priorState)); %#ok<NASGU>
            rng(seed, 'twister');
            u = mod(u + rand(1,n+1), 1);
        end
    end
    if ~isequal(size(u), [count, n+1]) || any(~isfinite(u(:))) || ...
            any(u(:) < 0 | u(:) >= 1)
        error('fusion:SobolInput', ...
            'Sobol inputs must be an array of 2^power rows in [0,1).');
    end
    u = max(u, realmin);

    % R=A+sigma2 I exactly. Conditional on the latent Gaussian with
    % covariance A, the station decisions are independent Bernoulli.
    variance = 0.97 * min(eig(R));
    A = R - variance * eye(n);
    standard = -sqrt(2) * erfcinv(2*u(:,1:n));
    kernel.latent = standard * chol(A);
    kernel.weights = repmat(1/count, count,1);
    kernel.sd = sqrt(variance);
    kernel.use_table = useTable;
    if stratified
        kernel.uniform = u(:,1);
        kernel.A = A;
        kernel.conditional = cell(1,n);
        otherDraws = standard(:,2:n);
        for anchor = 1:n
            other = [1:anchor-1, anchor+1:n];
            residualCovariance = A(other,other) - A(other,anchor)*A(anchor,other);
            residualCovariance = (residualCovariance + residualCovariance.') / 2;
            residuals = zeros(count,n);
            if ~isempty(other)
                residuals(:,other) = otherDraws * chol(residualCovariance);
            end
            kernel.conditional{anchor} = residuals;
        end
    end
end

function mass = unstratified_mass(p, kernel)
    rows = size(p,1);
    n = size(p,2);
    cuts = sqrt(2) * erfcinv(2*p);
    mass = zeros(rows,2^n);
    for row = 1:rows
        z = (kernel.latent - cuts(row,:)) ./ kernel.sd;
        [p0,p1] = bernoulli_tails(z, kernel.use_table);
        mass(row,:) = weighted_word_products(p0,p1,kernel.weights);
    end
end

function mass = stratified_mass(p, kernel, words)
    % Reflect bits with marginal p>1/2. All reflected positive bits
    % are consequently rare. In each nonzero word use its rarest positive
    % bit as the conditioning anchor; earlier bits must all be zero.
    rows = size(p,1);
    n = size(p,2);
    mass = zeros(rows,2^n);
    for row = 1:rows
        marginal = p(row,:);
        direction = 1 - 2 * (marginal > 0.5);
        cut = sqrt(2) * erfcinv(2*marginal);
        rare = min(marginal, 1-marginal);
        [~, priority] = sort(rare, 'ascend');
        flipped = zeros(1,2^n);

        for rank = 1:n
            anchor = priority(rank);
            if rare(anchor) == 0
                continue;
            end
            tail = max(rare(anchor) * kernel.uniform, realmin);
            observed = direction(anchor) * sqrt(2) * erfcinv(2*tail);
            conditionalLatent = kernel.conditional{anchor} + observed * kernel.A(anchor,:);
            z = (conditionalLatent(:,priority) - cut(priority)) .* direction(priority) ...
                ./ kernel.sd;
            [p0,p1] = bernoulli_tails(z, kernel.use_table);
            weight = rare(anchor) * (kernel.weights .* prod(p0(:,1:rank-1),2));
            afterAnchor = rank+1:n;
            firstWord = 2^(n-rank) + 1;
            lastWord = 2^(n-rank+1);
            flipped(firstWord:lastWord) = weighted_word_products( ...
                p0(:,afterAnchor), p1(:,afterAnchor), weight);
        end

        otherMass = sum(flipped(2:end));
        if otherMass < 0.1
            % Complement preserves the relative accuracy of rare words.
            flipped(1) = 1-otherMass;
        else
            z = (kernel.latent-cut) .* direction ./ kernel.sd;
            allZero = bernoulli_tails(z, kernel.use_table);
            flipped(1) = kernel.weights.' * prod(allZero,2);
            flipped = flipped ./ sum(flipped);
        end
        wordWeights = 2.^(n-priority);
        permutedIndex = double(words) * wordWeights.';
        reflected = sum((marginal > 0.5).* 2.^(n-1:-1:0));
        original = double(bitxor(uint32(permutedIndex), uint32(reflected))) + 1;
        mass(row,original) = flipped;
    end
end

function mass = weighted_word_products(p0, p1, weights)
    % Splitting the word into two factors allows a single BLAS product.
    % This avoids materializing a draws-by-2^N matrix for each candidate.
    midpoint = floor(size(p0,2)/2);
    left = partial_products(p0(:,1:midpoint), p1(:,1:midpoint));
    right = partial_products(p0(:,midpoint+1:end), p1(:,midpoint+1:end));
    byPrefix = left.' * (weights .* right);
    mass = reshape(byPrefix.',1,[]);
end

function values = partial_products(p0,p1)
    values = ones(size(p0,1),1);
    for i = size(p0,2):-1:1
        values = [values.*p0(:,i), values.*p1(:,i)]; %#ok<AGROW>
    end
end

function [negative, positive] = bernoulli_tails(z, useTable)
    radius = abs(z);
    if useTable
        tail = tabulated_tail(radius);
    else
        tail = 0.5*erfc(radius/sqrt(2));
    end
    opposite = z > 0;
    negative = 1-tail;
    negative(opposite) = tail(opposite);
    if nargout > 1
        positive = tail;
        positive(opposite) = 1-tail(opposite);
    end
end

function p = tabulated_tail(radius)
    % Match the accelerated search kernel's piecewise cubic interpolation.
    persistent coefficients
    spacing = 16;
    gridSize = spacing*(floor(37^2/2)+37)+2;
    if isempty(coefficients)
        u = (0:gridSize).' / spacing;
        z = sqrt(1+2*u)-1;
        cdf = 0.5*erfc(z/sqrt(2));
        slope = -exp(-0.5*z.^2) ./ (sqrt(2*pi) * (1+z) * spacing);
        value = cdf(1:end-1);
        derivative = slope(1:end-1);
        difference = diff(cdf);
        nextDerivative = slope(2:end);
        coefficients = [value, derivative, ...
            3*difference-2*derivative-nextDerivative, ...
            -2*difference+derivative+nextDerivative];
    end
    x = radius .* (0.5*radius + 1) * spacing;
    inside = x < gridSize;
    p = zeros(size(x));
    index = floor(x(inside));
    fraction = x(inside)-index;
    c = coefficients(index+1,:);
    p(inside) = ((c(:,4).*fraction+c(:,3)).*fraction+c(:,2)).*fraction+c(:,1);
    p(~inside) = 0.5*erfc(radius(~inside)/sqrt(2));
end

function [PD, delta, PFA] = np_fit(m0,m1,alpha)
    validateattributes(alpha, {'numeric'}, {'scalar','real','finite','>=',0,'<=',1});
    if ~ismatrix(m0) || isempty(m0) || ~isequal(size(m0),size(m1)) || ...
            any(~isfinite(m0(:)) | m0(:)<0) || any(~isfinite(m1(:)) | m1(:)<0)
        error('fusion:WordMass', 'Use matching finite nonnegative word masses.');
    end
    if iscolumn(m0)
        m0 = m0.';
        m1 = m1.';
    end
    candidates = size(m0,1);
    words = size(m0,2);
    PD = zeros(candidates,1);
    if nargout >= 2
        delta = zeros(size(m0));
    end
    if nargout >= 3
        PFA = zeros(candidates,1);
    end
    for i = 1:candidates
        a = m0(i,:);
        b = m1(i,:);
        positiveNull = a > 0;
        ratio = -inf(1,words);
        ratio(~positiveNull & b>0) = inf;
        ratio(positiveNull) = b(positiveNull) ./ a(positiveNull);
        % Logarithms preserve ordering if a finite ratio overflows.
        if any(isinf(ratio(positiveNull)))
            ratio(positiveNull) = log(b(positiveNull)) - log(a(positiveNull));
        end
        [~, order] = sort(ratio,'descend');
        nullOrdered = a(order);
        before = [0, cumsum(nullOrdered(1:end-1))];
        used = min(max(alpha-before,0),nullOrdered);
        allocated = ones(1,words);
        positive = nullOrdered > 0;
        allocated(positive) = used(positive) ./ nullOrdered(positive);
        PD(i) = b(order)*allocated.';
        if nargout >= 2
            delta(i,order) = allocated;
        end
        if nargout >= 3
            PFA(i) = sum(used);
        end
    end
end

function R = check_correlation(R)
    n = size(R,1);
    if ~isnumeric(R) || ~isreal(R) || ~isequal(size(R),[n,n]) || n < 1 || n > 10 ...
            || any(~isfinite(R(:))) || max(max(abs(R-R.'))) > 1e-13 ...
            || max(abs(diag(R)-1)) > 1e-13
        error('fusion:Correlation', ...
            'Expected a finite symmetric unit-diagonal correlation matrix, N <= 10.');
    end
    R = (double(R)+double(R).')/2;
    [~,flag] = chol(R);
    if flag ~= 0
        error('fusion:Correlation', 'Expected a positive-definite correlation matrix.');
    end
end

function p = check_margins(p,n)
    if iscolumn(p) && n > 1 && numel(p) == n
        p = p.';
    end
    if isempty(p) || ~ismatrix(p) || size(p,2) ~= n || ~isreal(p) || ...
            any(~isfinite(p(:)) | p(:)<0 | p(:)>1)
        error('fusion:Margins', 'Use one column per station with values in [0,1].');
    end
    p = double(p);
end

function value = get_option(options,name,default)
    value = default;
    if isfield(options,name) && ~isempty(options.(name))
        value = options.(name);
    end
end

function u = paper_search_sobol(count, dimension, seed)
%PAPER_SEARCH_SOBOL Rebuild the paper's fixed, scrambled search Sobol net.
% The integer direction numbers and digital shifts below describe the
% SciPy 30-bit LMS scrambles used in the original calculations. They are
% quadrature settings, independent of optimizers, thresholds and results.
% Return [] for a different seed or dimension.
    shift = [];
    directions = [];
    if dimension == 6 && seed == 671
        shift = uint32([217829116 453156520 956155509 899767789 778420392 1012025647]);
        directions = uint32([ ...
            602604809 358684875 174207233 73813489 42955757 24346199 10377054 4687907 3973148 1285400 722027 262400 199075 107282 48159 30767 10726 6098 2254 1821 606 462 207 104 39 23 9 6 2 1; ...
            881062493 624524091 1025224220 687629319 931049598 654705466 1044141306 710947463 884938900 622276541 1026057565 685257256 926985673 657136503 1041096230 709348787 881054769 624511003 1025213324 687626651 931042655 654717650 1044150998 710937970 884948691 622271659 1026050286 685248397 926976193 657140394; ...
            601813059 972977734 363843030 664564555 883373561 488594892 541017591 941558076 392101720 618654208 897963012 530625677 600396181 970853870 362726171 662726220 880816526 488748688 539624219 943521174 393102236 616645366 899791609 530531391 601806736 972973217 363852249 664557602 883371140 488596971; ...
            820010222 657866518 187855727 295554575 693102381 466924503 990620262 908389174 576593578 167826165 318660007 765343256 430816999 1021413847 809042604 666390485 185755233 299221532 704061699 465092420 1005643555 920753758 583407903 170245989 314458741 758574534 432811719 1006893062 820140518 657799711; ...
            714646225 517649244 152464366 654121322 973257534 846823952 270546077 754696332 420796601 176208162 599864043 940207968 865049634 341561388 718781347 519310632 160408894 639642366 989259624 839674582 278590736 748699844 422892826 168076894 588711875 955947449 870354062 351368093 714624534 517587685; ...
            943577566 312767600 413232551 232108499 685544166 184922017 346249115 632696837 547545332 526832120 811955272 114933985 1012207077 784154631 873555001 989027008 283208925 430033772 201467698 677612137 142493400 342061595 616969312 594530053 486004689 836471527 74725797 1009425874 750010994 924629187]);
    elseif dimension == 6 && seed == 672
        shift = uint32([1035087839 488939612 103180961 1036574329 646016855 1004533582]);
        directions = uint32([ ...
            964852113 355893791 139280052 113747173 51397325 23858483 16168999 6921047 2179866 1784180 599107 266573 215918 80249 39418 23632 8854 5838 4019 1626 544 262 147 76 54 30 12 5 2 1; ...
            579494400 830077911 696884797 1014476040 548709741 855208762 724789933 1059378729 581068100 826824371 699390538 1011836377 547352680 852102584 722920189 1058942118 579489996 830067097 696885937 1014468113 548705777 855202503 724784336 1059386997 581064631 826834142 699393777 1011828462 547340488 852108388; ...
            980926624 768812237 439127929 1050534064 595574384 298713968 944754354 741337622 423347424 1010147156 578022930 310853439 979726284 769985249 437003853 1048652636 592196945 300325445 945782455 739961792 421199280 1009459035 574872116 313450844 980937876 768815653 439139751 1050525851 595567483 298726489; ...
            688385554 991097724 143132590 379718056 876810213 535176517 557086265 759457458 1022927046 152386019 363304526 851829910 491166278 620218227 700235093 1005018086 146281212 385020525 881941984 528722726 566053214 769794968 1008346302 153189673 369053429 839371425 489656809 610790695 688231824 991027751; ...
            840174288 457981135 207667535 956909079 540847681 761051049 315211279 913846011 513309678 263768405 1040748108 578608148 747622260 351610803 845736705 460775045 212977232 967541152 547373711 755840932 304614667 907265966 514577283 259227297 1051053236 585612660 750814157 335835534 840213358 458190895; ...
            951632617 289428349 485144279 167224094 720218883 206897957 339892818 600427502 611351536 413409768 907614829 94920315 1050506749 798016484 807918907 995435738 307581273 487935504 145292768 708731036 245232690 351349763 576411707 643938742 451749864 926217277 104788714 1056799754 751310917 847621909]);
    elseif dimension == 11 && seed == 671
        shift = uint32([217829116 453156520 956155509 899767789 778420392 1012025647 616663540 47357896 900095812 885196234 951300053]);
        directions = uint32([ ...
            1029742890 472062304 205922352 80330294 65961391 24103676 13298632 7406715 3408784 1286926 560506 270363 210020 90715 33776 17895 15567 6727 2518 1971 984 455 224 87 39 31 8 4 3 1; ...
            813583265 657418108 997573534 730628323 869666765 633366348 940220250 700862716 809702039 654702496 994356147 732841219 870955311 636055295 943310022 703051374 813590060 657412969 997581203 730644343 869671405 633360713 940228185 700870039 809713444 654689182 994347404 732854966 870946610 636049619; ...
            1004406904 802080963 502905554 1066297717 619101991 334215560 954777337 786507652 522185475 1008549906 620920973 290361771 1003369133 804109777 500130687 1066846611 616681928 332636674 955984737 784387804 522759556 1007033050 623373749 293061999 1004415047 802084463 502893297 1066287672 619097481 334204399; ...
            1007394261 650633922 240020988 532267505 805103010 278297342 854936780 966616774 562287961 258629294 499365112 695911197 334879996 911358698 1018942848 640023219 243010612 536712065 791978100 283464834 846578280 960006617 561580396 257719103 495470782 699251778 328063241 918749940 1007237499 650395648; ...
            856971836 458648457 181239253 1067658570 643262404 758137373 361141156 909644181 528160574 158803011 966155636 617212956 745374795 304088467 861664375 459842829 171567043 1058246605 651994374 760361665 356770826 912541069 524869697 161018511 959299009 608560216 739367134 317792190 856982501 458491831; ...
            666581972 344886802 472757496 246823543 831675604 162919479 325776228 1065746615 1002184351 438976274 765888797 118234162 583253152 909705445 683771702 630741004 371809198 490433932 256335435 825241915 170814226 329237602 1053583746 948584106 427788138 739451834 90652343 580141195 887807388 721567757; ...
            778346669 1011726358 650751224 982409698 399922816 694710520 208308046 880357287 574404010 135705138 80314604 851308387 319466488 467749849 527047832 800368567 1030628304 665633321 967020697 356185034 716728886 247766924 902371485 558097690 142932095 114435353 822124364 335427441 462310339 489914046; ...
            928936162 294787566 1048781444 384709917 897624099 143440335 126423981 171763595 514168272 860153647 47312040 421036573 956789540 483730428 724215255 1003110569 89719424 321306948 665267944 799002528 704374385 584515576 1012059596 267826811 210229352 341416579 748926513 838248379 469538448 543303005; ...
            827566236 294069106 985176014 374133242 145353246 641417462 434764051 501576327 256812145 353901904 682626115 207934546 905947370 55774789 538627967 710033803 739492643 515010233 794168219 1062040902 78381912 315894892 446847868 1008636281 616180209 948513905 918549271 581436972 199403445 130822170; ...
            888030527 348323602 672054563 947322404 865264459 832915610 933844140 326295203 208257003 658084351 416673192 241689076 542454883 1033153806 277355780 193368174 55460565 129832274 610515963 524802535 725626861 1070238297 402266759 786781166 484452429 750084941 462888412 164919226 70444639 584753286; ...
            982295308 468811100 852581646 114462130 56854146 297548000 1049876770 149685233 484007718 814268589 401212607 1007859729 415505544 596727886 971887217 172918693 205632771 238740104 531783499 557737383 695716908 889153179 68869322 319968146 772344115 911918891 344903915 765620047 643170019 729398897]);
    elseif dimension == 11 && seed == 672
        shift = uint32([1035087839 488939612 103180961 1036574329 646016855 1004533582 1313606 686612899 436266169 1013732922 1147848]);
        directions = uint32([ ...
            810496561 382747633 161994397 83139769 34101675 25273982 14091494 7564026 2646861 1519240 821360 403879 224735 77613 48988 18952 13004 6599 3682 1872 542 479 254 80 57 21 13 7 2 1; ...
            827080733 792689382 959694759 586522894 848604607 758015838 980243901 538625312 829204629 789239413 958089537 583842597 850791684 756594445 977756070 538973385 827095435 792679209 959706663 586516001 848598569 758009313 980248196 538632629 829198654 789249947 958101750 583834662 850802348 756587921; ...
            788009988 979671461 496103209 733746694 838323743 314600968 762959446 1002259160 523803652 679733910 821412435 271837174 786954624 978672675 498649514 732474264 834710079 317147322 761544428 999281681 521143307 680865632 817970688 269865861 788015019 979666113 496094920 733752572 838328235 314591478; ...
            553501257 845049756 151057866 339817730 1046609057 482650297 688834363 646764100 928258262 150420592 399690176 973640397 513755331 781774433 537832098 852294864 154615705 338824628 1054862345 478640321 701043165 644829954 937251790 147246819 397007542 984175579 517094401 776579030 553563227 844908235; ...
            578902556 428317176 202910186 690537194 865454136 1050080573 297255410 658890620 495943119 251210402 785500553 813925003 1057877638 394262123 583622703 430461103 211438080 703329311 863963620 1055799426 286530913 655521731 497913201 242216356 773525564 812412407 1063723010 398916163 578934112 428114634; ...
            924343609 403337120 358013689 183788498 766861417 211838139 516639313 666467790 577732116 316947719 955469239 106680160 860274621 722631811 1018832762 896195405 447548223 346690071 194872332 760027035 265957958 507794799 641211258 568498078 287957824 972443927 71914053 858853745 703300637 1069041529; ...
            652712564 931383849 695037590 839016401 385843006 576828521 166824816 952061847 792621858 251806975 108229117 1027311474 278776871 527842177 425900931 671046730 913994916 687194114 806353559 368916394 545595132 177492705 972979108 759317574 263931210 93723642 1066208612 276429521 522623780 450903856; ...
            584255317 393175051 717275555 334831033 543752216 158002396 74634648 195011094 441645795 628720525 45463276 503549980 784240338 409799793 976539878 739256956 113699951 362806013 887664191 1025130525 948043433 840360652 678786266 234261657 249007599 285728825 1044776199 663718083 479467304 820410931; ...
            953128825 413823234 841104184 492054203 163674113 604706516 293757290 398544270 202167344 509628010 692463118 258966683 1042732246 53550301 545539079 728395558 799221320 351722525 747260787 890217314 115949837 463170711 312900911 910051498 643981016 821938506 1023945676 583987055 182818256 100344808; ...
            946492024 522122151 706969714 844225713 1019571959 1051527573 990416274 458508404 183650184 598697793 361258681 145924107 655860301 873042137 414862394 250196632 57246111 71645112 550880145 301238706 692771601 907349093 471407701 794723579 306776197 760138656 384786166 217830116 130465714 636932006; ...
            659626110 412416782 691237785 98727532 39814739 365830104 555106421 243469627 483687467 709018422 283234994 587005634 445753942 1012011785 621581801 223945046 136731302 191276794 512036295 1065392824 838646503 746487829 104984092 371007323 904325881 799034907 314239791 926666040 998598467 852900474]);
    end
    if isempty(shift)
        u = [];
        return;
    end
    index = uint32((0:count-1).');
    gray = bitxor(index, bitshift(index, -1));
    x = repmat(shift, count, 1);
    for bit = 1:ceil(log2(count))
        use = bitget(gray, bit) ~= 0;
        x(use, :) = bitxor(x(use, :), repmat(directions(:, bit).', nnz(use), 1));
    end
    u = double(x) / 2^30;
end
