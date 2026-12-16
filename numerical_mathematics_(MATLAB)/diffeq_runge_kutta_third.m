function [wi]  = rkThird(f,h,t0,tf,y0)
%Heun's third-order Runge-Kutta method 
%f = function, h = stepsize, t0 = initial time, tf = final time, y0 =
% y(t0)

steps = round((tf-t0)/h); 
wi = zeros(1,steps+1); wi(1,1) = y0;
counter = 0; 

while counter < steps 
    %set some temporary variables to make computation of
    %intermediate kij-values easier to read 
    ti = t0+(h*counter); 
    wii =  wi(1,counter+1); 
    
    ki1 = h * f(ti,wii); 
    ki2 = h * f(ti + (1/3)*h, wii + (1/3)*ki1); 
    ki3 = h * f(ti + (2/3)*h, wii + (2/3)*ki2); 
    
    wNext = wii + ((1/4)*(ki1 + 3*ki3)); 
    wi(1,(counter+2)) = wNext; 
    
    counter = counter + 1;
end 

end 