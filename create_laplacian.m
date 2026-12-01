function my_Laplacian = create_laplacian(string_params)
%construct the nxn discrete laplacian matrix

I_n = eye(string_params.n); % build the nxn identity matrix

my_Laplacian = circshift(I_n, -1);
my_Laplacian = -2*I_n + my_Laplacian;
my_Laplacian = circshift(I_n, 1) + my_Laplacian;

%doing this as subtracting deals with the weird edge cases
%that occur when n=1 and n=2
my_Laplacian(1,end) = my_Laplacian(1,end)-1; %delete unwanted 1 in top right corner
my_Laplacian(end,1) = my_Laplacian(end,1)-1; %delete unwanted 1 in bottom right corner

end