%function to compute the coefficients of a particular Fourier Series 
%@param function f, degree of approximation d, lower/upper Bound of approximation
%interval lBound/uBound 
%@return co (2*degree matrix with a_k @ (1,k) and b_k @(2,k) and a0
%@(1,degree+1) 

function [co] = fSeries(f,degree,lBound,uBound) 

%compute a0 
co(1,degree+1) = (1/pi) * integral(f,-pi,pi,'ArrayValued',true); %'ArrayValued',true

%compute a1-an & b1-bn
for currDegree = 1:degree
    g=@(x) cos(x*currDegree); 
    fcos=@(x) f(x)*g(x); 
    co(1,currDegree) = (1/pi)* integral(fcos,lBound,uBound,'ArrayValued',true); 
    
    h=@(x) sin(x*currDegree); 
    fsin=@(x) f(x)*h(x); 
    co(2,currDegree) = (1/pi)* integral(fsin,lBound,uBound, 'ArrayValued',true);
end 

end 