function fun = CEC2005_benchmark(index,dim)
%fhd=str2func('cec17_func');

switch(index)

    case 1
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,1);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 2
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,2);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 3
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,3);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 4
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,4);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 5
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,6);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 6
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,6);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 7
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,7);
        fun.lb=-600;   % Upper bound of real function
        fun.ub=600;    % Lower bound of real function

    case 8
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,8);
        fun.lb=-32;   % Upper bound of real function
        fun.ub=32;    % Lower bound of real function

    case 9
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,9);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 10
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,10);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 11
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,11);
        fun.lb=-0.5;   % Upper bound of real function
        fun.ub=0.5;    % Lower bound of real function

    case 12
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,12);
        fun.lb=-pi;   % Upper bound of real function
        fun.ub=pi;    % Lower bound of real function

    case 13
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,13);
        fun.lb=-3;   % Upper bound of real function
        fun.ub=1;    % Lower bound of real function

    case 14
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,14);
        fun.lb=-100;   % Upper bound of real function
        fun.ub=100;    % Lower bound of real function

    case 15
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,15);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 16
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,16);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 17
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,17);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 18
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,18);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 19
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,19);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 20
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,20);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 21
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,21);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 22
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,22);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 23
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,23);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 24
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,24);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function

    case 25
        fun.dim = dim;    % dimensionality of real function
        fun.fnc = @(x)benchmark_func(x,25);
        fun.lb=-5;   % Upper bound of real function
        fun.ub=5;    % Lower bound of real function


end
end