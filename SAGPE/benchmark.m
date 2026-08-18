function fun = benchmark(index,dim)
%fhd=str2func('cec17_func');

    switch(index)
        
         case 1 
             
            fun.dim = dim;    % dimensionality of model 1
            fun.lb=-5.12;   % Upper bound of model 1
            fun.ub=5.12;    % Lower bound of model 1
            fun.fnc = @Ellipsoid;
            
        case 2 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @Rosenbrock;
            fun.lb=-2.048;   % Upper bound of real function
            fun.ub=2.048;    % Lower bound of real function
        
        case 3 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @Ackley;
            fun.lb=-32.768;   % Upper bound of real function
            fun.ub=32.768;    % Lower bound of real function
        
        case 4 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @Griewank;
            fun.lb=-600;   % Upper bound of real function
            fun.ub=600;    % Lower bound of real function

        case 5 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @Rastrigin;
            fun.lb=-5;   % Upper bound of real function
            fun.ub=5;    % Lower bound of real function

        case 6 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @(x)benchmark_func(x,10);
            fun.lb=-5;   % Upper bound of real function
            fun.ub=5;    % Lower bound of real function
            
        case 7 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @(x)benchmark_func(x,16);
            fun.lb=-5;   % Upper bound of real function
            fun.ub=5;    % Lower bound of real function
            
        case 8 
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @(x)benchmark_func(x,19);
            fun.lb=-5;   % Upper bound of real function
            fun.ub=5;    % Lower bound of real function

        % case 9
        %     fun.dim = dim;    % dimensionality of real function
        %     fun.fnc = @spring_design;
        %     fun.lb=-2.048;   % Upper bound of real function
        %     fun.ub=2.048;    % Lower bound of real function

        case 10
            fun.dim = dim;    % dimensionality of real function
            fun.fnc = @spring_design;
            fun.lb=0;   % Upper bound of real function
            fun.ub=79.5;    % Lower bound of real function


            
    end
end