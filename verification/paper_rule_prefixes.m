function plan = paper_rule_prefixes(delta,n)
%PAPER_RULE_PREFIXES Compress a binary fusion rule into disjoint prefixes.
%   Station 1 is the most significant bit of the decision-word index.

    validateattributes(delta,{'numeric','logical'}, ...
        {'real','finite','vector','>=',0,'<=',1,'numel',2^n});
    delta = double(delta(:));
    constant = min(delta);
    value = delta-constant;
    count = numel(value);
    wordId = uint32((0:count-1).');
    changes = zeros(n,1);
    for i = 1:n
        neighbor = double(bitxor(wordId,bitshift(uint32(1),n-i)))+1;
        changes(i) = nnz(value ~= value(neighbor));
    end
    [~,order] = sortrows([-changes,(1:n).'],[1 2]);
    originalId = zeros(count,1);
    for i = 1:n
        originalId = originalId+2^(n-order(i))*double(bitget(wordId,n-i+1));
    end
    value = value(originalId+1);
    eventBits = false(count,n);
    eventWeight = zeros(count,1);
    eventLength = zeros(count,1);
    prefix = false(1,n);
    used = 0;
    visit(1,count,0);
    plan = struct('order',order(:).','constant',constant,'bits',eventBits(1:used,:), ...
        'weight',eventWeight(1:used),'length',eventLength(1:used));

    function visit(first,last,depth)
        weight = value(first);
        if all(value(first:last) == weight)
            if weight > 0
                used = used+1;
                eventWeight(used) = weight;
                eventLength(used) = depth;
                eventBits(used,1:depth) = prefix(1:depth);
            end
            return;
        end
        middle = floor((first+last)/2);
        prefix(depth+1) = false;
        visit(first,middle,depth+1);
        prefix(depth+1) = true;
        visit(middle+1,last,depth+1);
    end
end
