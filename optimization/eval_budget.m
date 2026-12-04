classdef eval_budget < handle
%EVAL_BUDGET Counter of objective evaluations with a hard limit.
%   B = eval_budget(OBJECTIVE, LIMIT, BLOCK) wraps a batched objective (one value
%   per row of its argument, to be maximized). B.evaluate(X) evaluates the rows of X
%   until LIMIT evaluations have been used; rows beyond the limit are not
%   evaluated and get the value -Inf. B.best and B.x are the best value and
%   argument seen so far; B.trace(k) is the best value after k*BLOCK evaluations
%   (BLOCK is the population size, so one block is one generation).
%   The random stream of the caller is restored after every call of the objective,
%   so that the randomization inside the objective does not change the search.

    properties
        objective
        limit
        block
        count = 0
        best = -Inf
        x = []
        trace = zeros(1,0)
    end

    methods
        function obj = eval_budget(objective, limit, block)
            obj.objective = objective;
            obj.limit = limit;
            obj.block = block;
        end

        function value = left(obj)
            value = obj.limit - obj.count;
        end

        function f = evaluate(obj, X)
            rows = size(X,1);
            f = -Inf(rows,1);
            k = min(rows, obj.left());
            if k <= 0
                return
            end
            state = rng;
            values = obj.objective(X(1:k,:));
            rng(state);
            values = values(:);
            f(1:k) = values;
            for j = 1:k
                obj.count = obj.count + 1;
                if f(j) > obj.best
                    obj.best = f(j);
                    obj.x = X(j,:);
                end
                if mod(obj.count, obj.block) == 0
                    obj.trace(end+1) = obj.best;
                end
            end
        end
    end
end
