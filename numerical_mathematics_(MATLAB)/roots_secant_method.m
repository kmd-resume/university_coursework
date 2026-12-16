%function mySecantMethod "mysec" 
%@param: function f, lower bound, upper bound, precision level epsilon
%@return: position of a root in the interval [lower bound, upperbound]
%within root +/- epsilon

function ro = mysec(f,p,q,e) 
counter = 0; 

while abs(p-q) > e 
    pNext = q - (((q-p)/(f(q)-f(p))) *f(q))
    if counter == 0
        p = pNext
    end 
    if counter == 1 
        q = pNext
    end
    if counter == 0 
        counter = counter + 1
    else
        counter = counter - 1
    end 
    diff=abs(p-q)
 end 
ro = p; 
end 