function [normColsA] = NormalizeMatrixColumns(A)

energyPerCol = sqrt(sum(abs(A).^2));
normColsA = A ./ repmat(energyPerCol, size(A, 1), 1);

end

