function [wi] = abThird(f,h,t0,tf,y0) 
%Adams-Bashford third-order method using Heun's third-order method
% as bootstrapping method 
% f = function, h = stepsize, t0 = initial time, tf = final time, y0 =
% y(t0) 

steps = round((tf-t0)/h); 
%wi = zeros(1,steps+1); wi(1,1) = t0;
counter = 3; 

%call to third-order Runge-Kutta
    %compute tf value for call
tf_n = t0 + (2*h);     
wStart = rkThird(f,h,t0,tf_n,y0); 
wEnd = zeros(1,(steps+1-3));
    %merge matrices into wi, which will be used now for Adams-Bashford 
wi = [wStart wEnd];  

%variables to store function evaluations 
savedA = t0 + (h*(counter-2)); 
savedB = t0 + (h*(counter-3));
 
while counter-1 < steps 
    %assign temporary variables to make computation of
    % the following approximation easier to read w_1 = w i-1
    ti  = t0 + (h*(counter-1));
    t_1 = savedA;  
    t_2 = savedB; 
    wii = wi(1,counter); 
    w_1 = wi(1,counter-1); 
    w_2 = wi(1,counter-2);  
   
    wNext = wii + (1/12)*h*( 23*f(ti,wii) - 16*f(t_1,w_1) + 5*f(t_2,w_2) ); 
    wi(1,(counter+1)) = wNext; 
    y=wi; 
    counter = counter + 1; 
    
    %saving values
    savedB = t_1; 
    savedA = ti; 
end 
    
end 