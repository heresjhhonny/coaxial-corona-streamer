function write_projected_scalar_table17g(T,path)
% Lossless decimal export of the existing verified scalar-table doubles.
% This changes serialization only: no sorting, deduplication, interpolation,
% timestamp adjustment, density projection, or solver/state alteration.
assert(istable(T),'Scalar output must be a table.');
names=T.Properties.VariableNames;nv=width(T);columns=cell(1,nv);
numeric=false(1,nv);tokens=cell(1,nv);
for j=1:nv
    assert(isvarname(names{j}),'Scalar CSV column names must be identifiers.');
    columns{j}=T.(names{j});
    assert(size(columns{j},2)==1,'Scalar CSV variables must be single columns.');
    if isnumeric(columns{j}) || islogical(columns{j})
        assert(isreal(columns{j}),'Scalar CSV requires real values.');
        assert(isa(columns{j},'double') || islogical(columns{j}), ...
            'Numeric scalar columns must be doubles (no lossy integer conversion).');
        numeric(j)=true;tokens{j}='%.17g';
    elseif isstring(columns{j}) || iscellstr(columns{j})
        tokens{j}='%s';
    else
        error('IVCSV:UnsupportedColumn','Unsupported scalar column: %s',names{j});
    end
end
fid=fopen(path,'w');assert(fid>=0,'Could not open scalar CSV: %s',path);
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',strjoin(names,','));
fmt=[strjoin(tokens,','),sprintf('\n')];row=cell(1,nv);
for i=1:height(T)
    for j=1:nv
        if numeric(j)
            row{j}=columns{j}(i);
        else
            if iscell(columns{j}),s=columns{j}{i};else,s=char(columns{j}(i));end
            % Quote text fields according to CSV rules, including quotes.
            row{j}=['"',strrep(s,'"','""'),'"'];
        end
    end
    fprintf(fid,fmt,row{:});
end
clear cleanup;
end
