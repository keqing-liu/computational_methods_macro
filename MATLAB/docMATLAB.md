# Matlab demonstration for non-linear solution methods
by **Keqing Liu, Xiamen University**

<br/>

This document explains some basic syntaxes for MATLAB. Keep in mind that the codes I provide in this module is not the most efficient way of coding. Instead, codes are written in a way such that they can better illustrate how we implement the algorithms we discuss in the lecture slides. Once you get more familiar with the algorithms and the MATLAB usage, you can try to write a more efficient code by yourself.


Let us begin with some MATLAB basics.

### 1. Variable types

To see the type of variable $x$:

```
class(x)
```

The following table shows some commonly used variable types in MATLAB

|Type|Description|Example|
|:---|:---:|:---:|
|char |Character array|```x = 'hello world'```|
|complex | Complex data|```x = 3 + 4i```|
|double| Double-precision floating point |```x = pi```|
|int8, int16, int32, int64| Signed integer |```y = int8(10)```|
|logical |Boolean true or false |```z = true```|
|single|Single-precision floating point|```y = single(3.2)```|
|struct|Structure|```bank = struct('name',['HSBC'],'capital',1, 'tech',0.5)```|
|uint8, uint16, uint32, uint64|Unsigned integer|```y = uint8(10)```|

Among those, we use 'struct' type quite frequently. There are two main reasons for this:

1. allocate relevant information within one struct helps readers to better understand the code,
2. to reduce the number of inputs when using function.

To call a variable within the struct, for example, the name of bank, we use
```
bank.name
```

### 2. Assignment

We use equality ```=``` to assign the variable on the right-hand side to the right-hand side. For example, 
```
m = bank.name
```
assigns the variable ```bank.name``` in the workspace to a variable called ```m```. If ```m``` was defined before this assignment, the variables stored in ```m``` is replaced by that in ```bank.name```. If not, new variable ```m``` is created in the workspace.

**Note**: ```x = y``` in MATLAB does not mean that you tell the equation "$x = y$" to MATLAB.

### 3. Script File 

To run codes in MATLAB, we can type and run each line of syntax in **command window**. 

But sometimes the code that solves the numerical solution of a model can involve running hundreds lines of syntaxes. To this end, we create a script file, for example, ```run_valueFunctionIteration.m``` that contains all the syntaxes. Once we run the script file, MATLAB executes all the syntaxes in the file.



### 4. Vectors

MATLAB is good at matrix operations.
The methods for creating vectors in MATLAB mainly include three types: direct input, colon operator, and using MATLAB functions. Let’s introduce them one by one below.

#### 4.1 Direct input

Vector elements need to be enclosed in square brackets ```[ ]```. The elements can be separated by spaces, commas, semicolons, or by pressing the ```Enter``` key to create the corresponding vector.
If the elements are separated by spaces or commas, a row vector is created.
If they are separated by semicolons or the ```Enter``` key, a column vector is created.
```
a = [1 2 3 4]
```
```
b = [1;2;3]
```
#### 4.2 Colon operator

We can use the command: ```A:step:B``` to create a row vector.
Here, ```A``` is the starting value, ```step``` is the increment or decrement step size, and ```B``` is the ending value (which may not necessarily be included exactly).
If step is equal to ```1```, it can be simplified to ```A:B```.
Let's look at a few examples below to make it easier to understand.
```
c = 1:2:7
```
```
d = 1:2:8
```
```
f = 10:-1:1
```
```
g = []
```
Empty elements can be used to delete columns and rows for matrixes.
Try the following syntaxes to see the outcomes that MATLAB return:
```
1:10:3
```
```
30:10
```
```
10:-10:50
```
```
10:-100:5
```
```
1:0:2
```


#### 4.3 Using MATLAB functions

Let's introduce a frequently-used function ```linspace```. It has two forms, with the difference being whether the third input parameter ```n``` is provided. If we do not specify ```n```, MATLAB will default to ```n=100```.

```linspace(a,b)```: This command is used to create a row vector, where the first element is ```a``` and the last element is ```b```, forming a vector with a total of ```100``` elements evenly spaced.
```
linspace(1,2) 
```
```linspace(a,b,n)```: This command is used to create a row vector, where the first element is ```a``` and the last element is ```b```, forming a vector with a total of ```n``` elements evenly spaced.
```
linspace(1,100,10) 
```
```
linspace(0,2*pi,10) 
```

#### 4.4 Edit, Add and Delete Elements

We can change one element by using the following syntax:
```
A = [1:5]
A(3) = 10
```
For more than one elements:
```
A(1:2) = 5:-1:4
```
To delete elements, we can use empty vector:
```
A(3) = []
A(end) = []
```
We extend the dimension of a vector by assigning values to elements that exceed the maximal dimension of matrix `A`.
```
A(6) = 1
```
If we do this, the other elements that exceed the maximum dimension but to which we haven't assigned values will be '0'.


### 5. Matrixes

The ways to create matrixes are similar to vectors, except that matrixes have two dimensions: rows and columns.

#### 5.1 Direct input
Elements in the same row of a matrix are separated by spaces or commas ```,```, while rows are separated by semicolons ```;``` or the ```Enter``` key.

```
a = [1 2 3; 4 5 6]
```

#### 5.2 MATLAB functions

Commonly used functions: `zeros`,`ones`,```eye```.
`zeros(m,n)` generates a `m`-row, `n`-column matrix with all `0` elements.
```
x1 = zeros(2,3)
```
`ones(m,n)` generates a `m`-row, `n`-column matrix with all `1` elements.
```
x2 = ones(3,4)
```
`eye(n)` generates a `n \times n` identity matrix. We can also use ``eye(m,n)`` to create a `m`-row, `n`-column matrixes with `1` elements on the diagonal line but `0` elsewhere.
```
x3 = eye(4)
```
To create matrixes with random numbers, we often use the following functions: `rand` (uniform distribution `[0,1]`),`randn` (standard normal distribution $\mathcal{N}\in (0,1)$),`randi` (random integers).
```
y1 = rand(2)
```
```
y2 = rand(3,4)
```
```
y3 = randi([1,6],1,100)
```
```
y4 = randn(3)
```
Other frequently used functions are `diag` and `blkdiag`.
`diag` function can be used to take diagonal elements from a matrix or create a $n\times n$ matrix with a $n \times 1$ array as diagonal elements.
```
diag([1,2,3])
```
```
diag([1,2,3],-1)
```
```
A = [1:3;4:6;7:9]
diag(A)
```

#### 5.3 Referencing Matrix Elements
We can use column and row numbers to find the elements of a matrix. We can use both scalars, vectors or even matrixes (logical) to find elements.
```
a = randi([1,10],3,4)
```
```
a(1,2)
```
```
a(1:2:end, 1:2:end)
```
```
a(1,:)
a(1,1:end)
```
`size()` returns the row and column of the input, in the form of a 2-element vector.
```
s = size(a)
a(s)
```
Or
```
[r, c] = size(a)
```


#### 5.4 Reshaping, Sorting Elements in Matrixes
Other frequently used functions include `reshape`,`sort`, and `sortrows`.
`reshape` function can change the column/ rows of a matrix without changing the elements. 
```
A = 1:12
reshape(A, 3,4)
```
See the elements and find out how MATLAB rearrange the elements.
We can also use colon to reshape a matrix into a column vector.
```
A(:)
```
`sort()` function helps to sort the elements of a matrix in a ascending/descending order.
```
A = randi([1 10], 3, 4)
sort(A)
sort(A,'descend')
sort(A,2)
[sA, ind] = sort(A)
```
Sometimes, we want to sorts the rows of a matrix in ascending order as a group.
In this case, `sortrows()` can achieve that.


#### 5.5 Catenate and Repeating Matrixes
When merging data, it is useful to use `cat` function. 
To catenate ```A``` and ```B``` in horizontal dimension, we can do the following:
```
A = [1 6 7; 4 5 7]
B = [3 1; 5 10]
horzcat(A,B)
```
But the number of rows for `A` and `B` should match. Similar condition applies to vertical catenation.



Repeating matrix ```A```.
```
A = 1:5;
B = repmat(A,3,1)
```
```
A2 = [1 2; 3 4];
B2 = repmat(A,2,3)
```


####  Relational Operators

In MATLAB, relational operators are used to compare values and return logical results. The relational operators available are:

1. **`==`** : Equality,  checks if two values are equal.  **Example**: `3 == 4`
If the relation is true, MATLAB will return logical value `1`, otherwise it will return `0`.

2. **`~=`** : Inequality, checks if two values are not equal.  **Example**: `5 ~= 3`

3. **`<`** : Less than  

4. **`<=`** : Less than or equal to  

5. **`>`** : Greater than  

6. **`>=`** : Greater than or equal to 

These operators can be used to perform element-wise comparisons on arrays and matrices in MATLAB:
```
A = [2 4 5]; B = [2; 5]; A == B
```

Sometimes , logical variables can be used as `1` and `0` in practice. See the following example.

```
x = randi([1 10], 3, 4)
y = x >5
sum(y)
sum(y(:))

```



#### Logical Operators

In MATLAB, logical operators are used to perform logical operations on arrays and matrices, returning logical true (`1`) or false (`0`) results. The logical operators available are:

1. **`&`** : Logical AND  
   - **Description**: Returns true if both operands are true.  
   - **Example**: `a & b`  
   - **Note**: In MATLAB, non-zero values are considered as logical value `1`.

2. **`|`** : Logical OR  
   - **Description**: Returns true if at least one of the operands is true.  
   - **Example**: `a | b`  
   - **Note**: For element-wise logical OR, use this operator. For short-circuiting behavior (i.e., evaluating the second operand only if the first operand is false), use `||`.

3. **`~`** : Logical NOT  
   - **Description**: Returns true if the operand is false, and false if the operand is true.  
   - **Example**: `~a`

These logical operators are essential for control flow and conditional operations in MATLAB programming. However `NaN` and complex numbers cannot be used for logical operations.

We can use logical operations to construct logical matrixes, we can use logical matrixes to find the corresponding elements!


Some other useful functions include `all`, `any`, and `find`.


### 6. If statement

```if```, ```elseif```, ```else``` syntax execute statements if condition is true. The following is a general structure of if statement syntax
```
if expression1
    statement1
elseif expression2
    statement2
else
    statement3
end 
```
The above syntaxes works as follows. It first evaluate ```expression1```. If ```expression1``` is true,  executes ```statements1```. Otherwise, evaluate ```expression2``` and the part of syntaxes  in ```statements2```  when the expression is true, and so on. 

An expression is true when its result is nonempty and contains only nonzero elements (logical or real numeric). Otherwise, the expression is false. The elseif and else blocks are optional. 

In the above example of ```myfactorial``` function, The logic is as follows: I first evaluate if the input ```n``` is a positive number. If not, MATLAB returns the text, saying "The input is negative or zero, please try again!"; If the input is indeed a positive number, I evaluate if ```n``` is *very* close to an integer that is closest to it. If not, returns the text, saying "The input is positive but not an integer, please try again!"; If so, calculate the factorial of the closest integer as output using **for loop**, which we will explain later.

**Question**: Why don't I evaluate if the input is an integer using ```isinteger()``` function?

### 7. For loop

For loop is used to repeat some syntaxes for specified number of times. The general structure is
```
for index = values
   statements
end
```
It executes a group of ```statements``` in a loop for a specified number of times. `values` has one of the following forms:
* ```initVal:endVal```: Increment the index variable from initVal to endVal by 1, and repeat execution of statements until index is greater than ```endVal```.
* ```initVal:step:endVal```: Increment index by the value step on each iteration, or decrements index when step is negative.

In the ```myfactorial()``` example, I multiplied the index ```m``` by the output (initialized as $1$) sequentially  from $1$ to the closest integer to $n$.

**Example**
```
x = randi([1 8], 6,1)
s = 0;
for ii = x
    s = ii + s
end 
```



To programmatically exit the loop, use a ```break``` statement. To skip the rest of the instructions in the loop and begin the next iteration, use a ```continue``` statement. Also, **while loop** can do similar tasks as for loop. We will explain once we see examples.


### 8.  While loop

```
while expression
   statements
end
```
The above code executes ```statements``` when `expression` is `true`, and it stops when `expression` is false.

**Example**

```
y = 1; n = 1;
while y<=10
    n = n+1;
    y = y + 1/n;
end
```


### 9. Function

function ```[y1,...,yN] = myfun(x1,...,xM)``` declares a function named ```myfun``` that accepts inputs ```x1,...,xM``` and returns outputs ```y1,...,yN```. In most cases, the structure of syntaxes are as follows:

```
function [y1,...,yN] = myfun(x1,...,xM)

    ...

end
```

You can save your function:

* In a function file which contains only function definitions. The name of the file must match the name of the first function in the file,

or 

* In a script file which contains commands and function definitions. Functions must be at the end of the file. (only for 2016b and later versions of MATLAB)

MATLAB provides a lot of built-in functions for daily uses. For example ```max()``` provides the maximal value of an array (if the input is a matrix, it finds the maximal values for each column).

We do not list all built-in functions. But you can find them using search engine or from the MATLAB handbook.

To find more details of a build in function, for example, you can use ```help``` command:

```
help max
```

For example, if one wants to find the factorial of an input ```n```:
$$
n! = 1 \times 2 \times ... \times (n - 1) \times n
$$
There is a built-in function called ```factorial(n)```. But instead, you can write your own version of function that calculate the factorial of $n$. Following is one example

```
function output = myfactorial(n)
    if n <= 0
        disp('The input is negative or zero, please try again!');
    elseif abs(n - round(n))>1e-6
        disp('The input is positive but not an integer, please try again!');
    else
        output = 1;
        for m = 1:round(n)
            output = output*m;
        end 
    end 
end
```
You can see that the above function uses a lot of built-in functions such as ```disp()```, ```round()```

* `disp()` is used to display array $X$ without printing the array name,
* `round()` finds the closest integer to the input $X$.

The above code uses **if condition** and **for loop** command.







## (I). Value function iteration

The following files show the algorithms of value function iterations (VFI) for a stochastic growth model we present in the lecture slides.

1. ```rbc_valueIteration.m``` is the main script file that executes the procedure of VFI.
2. ```rbc_VI.m" is a function``` that finds the optimal value, given the grid of future values (stored in ```v_old```), capital (```k```) and technology (```z```).
3. ```tauchen.m``` is a function that discretize the AR(1) process of technology into finite points following the method proposed by Tauchen. 
4. ```allterp11.m``` is a function that find the linear interpolated value of a sequence of points.

We will explain several blocks of the main script file ```rbc_valueIteration.m```.

```
clc
clear all
close all
```
This part is simply house-keeping.

```
P  = struct();                   % Parameters
SS = struct();                   % Steady states
G  = struct();                   % Grids
```
Define the struct variables that stores parameters (```P```), steady states(```SS```), and grids (```G```). Unlike tuple in Julia, struct variables in MATLAB can be empty initially and add categories later.


```
% Technology
P.aalpha = 0.3;                  % Capital Share
P.bbeta  = 0.991;                % Discount factor
P.ddelta = 0.0196;               % Depreciation

% Preference parameters
P.ggamma = 5;

% Productivity shocks
P.llambda = 0.95;                % Persistence parameter of the productivity shock
P.ssigma  = 0.007;               % S.D. of the productivity shock Z

% Compute Steady State values, not necessary
SS.lss = 1/3;
SS.kss = ((1-P.bbeta*(1-P.ddelta))/(P.aalpha*P.bbeta))^(1/(P.aalpha-1))*SS.lss;
SS.css = (SS.kss^P.aalpha)*(SS.lss^(1-P.aalpha))-P.ddelta*SS.kss;
P.nnu  = SS.css/((1-P.aalpha)*SS.kss^P.aalpha*SS.lss^(-P.aalpha)*(1-SS.lss)+SS.css);
SS.vss = ((SS.css^P.nnu*(1-SS.lss)^(1-P.nnu))^(1-P.ggamma))/(1-P.ggamma);
```
This block assigns reasonable values for parameters and solves the steady states of the economy (when shock is zero). However, the steady state is not useful information when we use VFI to solve the grid of value function.

```
pRange_k_grid = 0.9;        
G.k_min = (1-pRange_k_grid)*SS.kss;
G.k_max = (1+pRange_k_grid)*SS.kss;
G.k_pts = 41;

G.k_grid  = linspace(G.k_min,G.k_max,G.k_pts);
G.k_dim = length(G.k_grid);
```
We consider the state space of 10% to 190% capital, and choose $41$ nodes for the capital dimension. 
We use built-in function ```linspace()``` to arrange the equal distance for these 41 nodes close to each other.
If the steady state capital is $\bar{k}$, then the grid of capital looks
$$
\underbrace{[10\% \bar{k}, \ 14.5 \% \bar{k}, ..., \ 95.5 \% \bar{k},\ \bar{k},...,\ 185.5\%,\ 190 \% \bar{k}]}_{41 \textrm{ nodes}} 
$$

The following block finds the nodes to imitate AR(1) process of technology. 

```
G.z_dim = 5;                     % number of nodes for technology process Z

[G.Z,G.PI] = tauchen(G.z_dim,0,P.llambda,P.ssigma,3); % find grid points and transition matrix using tauchen method

G.s_grid = ones(G.k_dim,G.z_dim); % size of state grids (the structure of solutions)
```
To reduce the number of grids, here we choose only $5$ nodes for TFP process. 

The output of function ```tauchen.m``` is a Markov chain with $5$ possible realizations (saved in ```G.Z```), and  ```G.PI``` is the transition probability from one realization to another in the next period, which takes the following form:
$$
\textrm{G.PI} = \left[\begin{array}{ccccc}
p_{11}&p_{12}&p_{13}&p_{14}&p_{15}\\
p_{21}&p_{22}&p_{23}&p_{24}&p_{25}\\
p_{31}&p_{32}&p_{33}&p_{34}&p_{35}\\
p_{41}&p_{42}&p_{43}&p_{44}&p_{45}\\
p_{51}&p_{52}&p_{53}&p_{54}&p_{55}
\end{array} \right]
$$
where $p_{ij}$ is the probability that the next period technology becomes $Z_j$ when today's technology is $Z_i$.
Alternative method of discretization is **Gauss-Hermite quadrature**.

After we determine the nodes of capital and technology, we obtain the structure of two dimensional grids for the value function (stored in ```G.s_grid```).

```
v_guess = ones(size(G.s_grid)).*SS.vss;

% preparation for loop
v_old = v_guess;
v_update = zeros(size(G.s_grid));
l_update = ones(size(G.s_grid))*SS.lss;
c_update = ones(size(G.s_grid))*SS.css;
diff_v = v_update - v_old;

maxIteration = 1000;
v_history = zeros(length(G.k_grid),maxIteration);
```
We make our first guess of value function, which is stored in ```v_guess```. My initial guess is steady-state value. (**Question:** what does the all the grid points being steady state mean?)

Due to the contraction mapping, the VFI will make the value grid converge to a fixed grid, no matter what is your initial guess.

Here, `ones(size(G.s_grid))` generates the matrix that has the same dimension as ```G.s_grid``` (the dimension information is provided by function ```size()```), but the elements are all $1$ (this is what ```ones()``` function does). ```.*``` means multiplication of each element of matrix by a scalar, which is the steady-state value ```SS.vss``` here.

We set the maximal times of iteration to be $1000$, and ```v_history``` saves the historical value function grid for each iteration.

Following is the iteration part:
```
IterationStep = 0

while (max(max(abs(diff_v)) > 0.1)) && (IterationStep < maxIteration)

    for j = 1:G.z_dim
        for i = 1:G.k_dim
            z      = G.Z(j);          % z, k is the states of productivity and capital on the grid point
            k      = G.k_grid(i);     % T_z is the transition probability for the next period productivity when the current TFP is z
            T_z    = G.PI(j,:);
            v_update(i,j) = rbc_VI(P,G,z,k,T_z,v_old);   %  find the maximal value given k,z, and v_old
        end
    end

    v_history(:,IterationStep+1) = v_update(:,3);
    diff_v = v_update - v_old;
    v_old = v_update;
    IterationStep = IterationStep + 1

end
```
Here we use **while loop**, saying that we run the statements within ```while ... end``` when the conditions ```(max(max(abs(diff_v)) > 0.1))``` **and** ``` (IterationStep < maxIteration)``` are satisfied. The logical operator ```&&``` means **and** (```||``` means **or**), and ```(max(max(abs(diff_v)) > 0.1)) ``` is the maximal difference between the old grid ```v_old``` and the updated grid value ```v_update```. The above while loop says that we execute the syntaxes between ```while ... end``` if we do not have a "fixed point" grid and if the iteration number is smaller than $1000$.

There are two nested for loops. It finds out what is the maximal value taking as given $k$ and $z$,
and we go through all the possible realizations of $k$ and $z$ (all nodes on the grid). Now we explain the function ```rbc_VI.m```

```
function [v_max] = rbc_VI(P,G,z,k,T_z,v_old)
    ...
end
```
This function uses parameter (```P```), grid information ```G```, capital and technology nodes (```z``` and ```k```), transition probability (```T_z```), and the value grid obtained from the last iteration (```v_old```) 

Following are the syntaxes within the function:

```
l_int  = [0.02:0.02:1];     % all possible discretized choice of labor
lpts   = length(l_int);     % number of nodes for labor
c_max = exp(z).*k.^P.aalpha.*l_int.^(1 - P.aalpha) + (1 - P.ddelta).*k;   % the corresponding feasible consumption at maximum
cpts  = 41;                 
c_grid = zeros(cpts,lpts);   % space for consumption grids
kp_grid = zeros(cpts,lpts);  % space for next period capital grids
v_grid = zeros(cpts,lpts);   % space for policy function value grids
```
We know that in the model, no matter what $k$ and $z$ they are for today, households can choose labor from $[0,1]$. The syntax ```[0.02:0.02:1]``` generates the following nodes for labor
$$
\underbrace{[0.02, 0.04, 0.06, ..., 0.98, 1]}_{51 \textrm{ nodes}}.
$$

Considering all the above nodes of labor choices ($l_i$), we can find the maximal consumption ($c^{max}_i$) that agents can choose from the resource constraint:
$$
c^{max}_i = e^{z} k^{\alpha} \times l_i^{1 - \alpha} - (1 - \delta) k 
$$
Once we find the maximal feasible consumption $c^{max}_i$ given $l_i$, we can use ```linspace()``` function to generate linearly equally spaced points between $0$ and $c^{max}_i$, which looks like
$$
c_i \in \underbrace{\{0,\ 2.5\% c^{max}_i, \ 5\% c^{max}_i, ...,\ 97.5\% c^{max}_i,\ c^{max}_i \}}_{41 \textrm{ nodes}}.
$$
Considering all possible nodes of choices on $(c_i,l_i)$, we can calculate the next period capital, $k'$:
$$
k' = e^{z} k^{\alpha} \times l_i^{1 - \alpha} - (1 - \delta) k - c_i.
$$
Following is the code that finds the next period capital. The for loop means that we are considering all possible choices of $l_i$, see the use of calculation with ```.```:
```
    for i = 1:lpts
        c_grid(:,i)= linspace(0,c_max(i),cpts);
        kp_grid(:,i) = exp(z).*k.^P.aalpha.*l_int(i).^(1 - P.aalpha) + (1 - P.ddelta)*k - c_grid(:,i);
    end
```
Till this stage, we find the next period capital $k'_{i,j}$ given $(c_i,l_j)$. Taking as given the future value grid ```v_old```, we can find the future expected value in the following Bellman operator:
\begin{equation}
\Bigg\{\frac{(c_i^{\nu} (1 - l_j)^{1 - \nu})^{1 - \gamma}}{1 - \gamma} + \beta \mathbb{E}_t V_{old}(k', z') \Bigg\}
\end{equation}
Suppose today's technology is $Z_m$. Since the future technology is given by $z' \in \{Z_1,...,Z_5 \}$ with probability $(p_{m,1},...,p_{m,5})$, the expected value on the right-hand side is approximately given by
$$
\beta \mathbb{E}_t V_{old}(k', z')  \approx \beta \sum_{n = 1}^{5} p_{m,n} v_{old}(k',z_n).
$$
The only problem is that the future value of capital $k'$ does not always locate right on the node. For example, the future value of capital we find is $k' = 1.1$, but the capital nodes are $(0.2,0.4, 0.6,..., 1.8, 2)$. In this case we use linear interpolation to find the fitted value, and the function ```allterp11.m``` can do the work.

Then, what we need to do is to find the choice node $(c^*_i, l^{*}_j)$ that maximizes the value function. Since we will calculate the values for each node $(c_i, l_j)$, we can choose to store the temporary maximal value and the location of nodes, and that will find the maximum once we execute the calculation for all nodes. 

```
    v_max = -inf;

    for i = 1:lpts
        for j = 1:cpts
            c  = c_grid(j,i);
            l  = l_int(i);
            kp = kp_grid(j,i);
            vp = zeros(G.z_dim,1);
            for m = 1:G.z_dim
                vp(m) = allterp11(G.k_grid, kp, v_old(:,m));
            end 

            v_grid(j,i) = (c^P.nnu*(1 - l)^(1 - P.nnu))^(1 - P.ggamma)/(1 - P.ggamma) + P.bbeta * dot(T_z,vp);

            if v_grid(j,i) > v_max
                v_max = v_grid(j,i);
            end 
        end 
    end 
```
We just need to let the MATLAB execute the iterations hoping that it could converge!

