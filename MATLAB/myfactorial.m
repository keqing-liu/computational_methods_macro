% MYFACTORIAL solves the factorial of n, if n is a non-negative integer

function output = myfactorial(n)

    output = [];
    if n <= 0
        disp('The input is negative or zero, please try again!');
    elseif abs(n - round(n))>1e-10
        disp('The input is positive but not an integer, please try again!');
    else
        output = 1;
        x = 1:round(n);
        for m = x
            output = output*m;
        end 
    end 
end

