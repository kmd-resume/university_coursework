%this function evaluates a Newton Nested Polynomial 
%@param: [ai] an array of coefficients for the Newton Nested Polynomials
%        [xs] an array of x-values at which the polynomial is to be evaluated
%@return: [ys] an array of evaluations at the given x-values using the
%         Newton-Nested Polynomial

function [ys] = evaNNF(ai,xs)
xsLength = size(xs,2);
aiLength = size(ai,2); 

for xis = 1:xsLength
    %calculation last step 
        %logs 
    xi = xs(1,xis); 
    an = ai(1,aiLength); 
    an_1 = ai(1,aiLength-1); 
    xn_1 = xs(1,xsLength-1); 
    result = ai(1,aiLength-1)+(xi-xs(1,xsLength-1))*ai(1,aiLength);
    
    %calculation other terms 
    for rTerm = aiLength-2:-1:1
        %logs 
        zAk = ai(1,rTerm); 
        zXk = xs(1,rTerm); 
        result = ai(1,rTerm) + ((xi - xs(1,rTerm))* result); 
    end 
    %write result into output array 
    ys(1,xis) = result;
end
