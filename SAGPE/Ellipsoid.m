function obj = Ellipsoid(var)

    obj=0;
    for i=1:length(var)
    obj=obj+var(i)*var(i)*i; 
    end
end