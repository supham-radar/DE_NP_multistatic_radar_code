function points = paper_sobol_points(count, dimension)
%PAPER_SOBOL_POINTS Unscrambled Sobol points starting at the zero vector.
%   The first 16 dimensions use the Joe--Kuo direction numbers (D(6)).
%   This small generator keeps the check independent of toolbox licensing.

    validateattributes(count, {'numeric'}, {'scalar','integer','>=',1,'<=',2^32});
    validateattributes(dimension, {'numeric'}, {'scalar','integer','>=',0,'<=',16});
    if dimension == 0 || count == 1
        points = zeros(count,dimension);
        return;
    end

    persistent directions
    if isempty(directions)
        directions = direction_numbers();
    end
    index = uint32((0:double(count)-1).');
    gray = bitxor(index,bitshift(index,-1));
    coordinates = zeros(count,dimension,'uint32');
    for bit = 1:ceil(log2(double(count)))
        active = bitget(gray,bit) ~= 0;
        for j = 1:dimension
            coordinates(active,j) = bitxor(coordinates(active,j),directions(j,bit));
        end
    end
    points = double(coordinates)*2^-32;
end

function directions = direction_numbers()
    polynomial = uint32([1,3,7,11,13,19,25,37,41,47,55,59,61,67,91,97]);
    initial = uint32([1,0,0,0,0,0; 1,0,0,0,0,0; 1,3,0,0,0,0; ...
        1,3,1,0,0,0; 1,1,1,0,0,0; 1,1,3,3,0,0; 1,3,5,13,0,0; ...
        1,1,5,5,17,0; 1,1,5,5,5,0; 1,1,7,11,19,0; 1,1,5,1,1,0; ...
        1,1,1,3,11,0; 1,3,5,5,31,0; 1,3,3,9,7,49; ...
        1,1,1,15,21,21; 1,3,1,13,27,49]);
    directions = zeros(numel(polynomial),32,'uint32');
    for j = 1:32
        directions(1,j) = bitshift(uint32(1),32-j);
    end
    for i = 2:numel(polynomial)
        degree = floor(log2(double(polynomial(i))));
        for j = 1:degree
            directions(i,j) = bitshift(initial(i,j),32-j);
        end
        for j = degree+1:32
            base = directions(i,j-degree);
            value = bitxor(base,bitshift(base,-degree));
            for k = 1:degree-1
                if bitget(polynomial(i),degree+1-k)
                    value = bitxor(value,directions(i,j-k));
                end
            end
            directions(i,j) = value;
        end
    end
end
