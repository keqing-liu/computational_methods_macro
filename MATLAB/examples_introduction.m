% one example of for loop

s0 = 0;
for n = 1:1000
   s0 = n + s0;
    if s0>=10000
        break
    end 
end 


% example 2
s = 0
x = randi([1 10],1,5)
for m = x
    s = s + m;
end 

x = 1:1e5
y = 0;

% example 3
for ii = x
    y = y+1/ii;
    if y >10
        disp(ii)
        break
    end
end

% example 4
for ii  = 1:10
    if mod(ii,2) ~=0
        continue
    end
    disp(ii)
end

%--------------------------------------------------------------

% one example of if-elseif-else-end syntaxes
x = 10;
if x<= 0
    y = 0;
elseif x<=1
    y = exp(x);
elseif x<=4
    y = x^2;
else
    y = log(x);
end
disp(['The value of y is ', num2str(y)]);


% example 2
xx = [1 1 0];
if xx(1)
    yy = 10;
end

% example 3
 z = 1; n = 1;
 while z<=10
     n = n+1;
     z = z + 1/sqrt(n);
 end
disp(['The value of z is ', num2str(z)]);




 










