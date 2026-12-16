%computes the eigenvalues and corresponding eigenvectors for a
%symmetric matrix A to a given accuracy 
%@param: symmetric matrix A, desired accuracy level err
%@return: eigenvalues es, corresponding eigenvectors concatenated to a
%matrix 
function [es,vs] = invPow(A,err)

%step 1: identify the n = size(A,1) approximations to the eigenvalues mu 
for row = 1:size(A,2) 
    mus(1,row)=A(row,row); 
end 

%step 2: compute eigenvalue and eigenvector using inverse power method 
%"_" notation for minus 
for aMu = 1:size(mus,2) 
   %prepare (A-mu*I)^-1 
    I = eye(size(A,1)); 
    mu = mus(1,aMu); 
    muI = mus(1,aMu)*I; 
    A_muI = A - muI; 
    A_muIInv = inv(A_muI); 
    
    %prepare x0 
    x = zeros(size(A,1),1); 
    x(aMu,1) = 1; % x(2,1) = 1; x(3,1) = 1; 
    
    %define error variable,set to some arbitrary limit above err 
    currErr = err + 1; 
  
    %iterate to desired accuracy level 
    while currErr > err 
        y = A_muIInv * x;
        
        %some logs 
        %z_iNy= norm(y,inf); 
        %z_norm_y = y*(1/norm(y,inf)); 
        %z_x_norm_y = x - (y*(1/norm(y,inf))); 
        
        %yfE = y for Error calculation 
        
        yfE = y; 
        if (yfE(aMu,1) - -1 < 0.001) 
            yfE = yfE * -1; 
        end 
        
        % for error term, see Faires & Burden 9th, page 585 step 10
        currErr = norm( x - (yfE*(1/norm(yfE,inf))) ,inf); 
        
     %compute next x(n+1)
        xLast = x; 
        x = y * (1/norm(y,inf));
        
        if (x(aMu,1)- -1 < 0.00001) 
            x = x * -1; 
        end 
        %v = A*x; 
    end
  
    v = A*x; 
    
    %adding new results to output 
    %es(1,aMu) = v(aMu,1); 
    es(1,aMu) = ( xLast.'*A*xLast )/( xLast.'*xLast); 
    
    if (aMu == 1)
        vs = x; 
    else
    vs = [vs,x]; 
    end 
    
end 

end 
    
    
    






