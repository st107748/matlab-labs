function U = trajectory(m,y,h,n,A)
U = zeros(numel(y),n + 1); U(:,1) = y;
for j = 1:n
    U(:,j + 1) = advance(m,U(:,j),h,A);
end
end