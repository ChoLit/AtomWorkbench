function out=atom_derived(q,expression)
% Evaluate vector arithmetic without executing MATLAB code.
src=regexprep(char(expression),'\s','');
tokens=regexp(src,'[A-Za-z][A-Za-z0-9_]*|(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?|[-+*/()]','match');
assert(~isempty(tokens) && numel(tokens)<=128 && strcmp([tokens{:}],src),'仅支持参数、数字、四则运算、括号、mean 和 abs。')
pos=1;out=expressionValue();
assert(pos>numel(tokens),'表达式尾部多余字符。')
if isscalar(out),out=repmat(out,height(q),1);end
out(~isfinite(out) | q.Status~="ok")=NaN;
    function y=expressionValue()
        y=product();
        while pos<=numel(tokens) && ismember(tokens{pos},{'+','-'})
            op=tokens{pos};pos=pos+1;z=product();
            if strcmp(op,'+'),y=y+z;else,y=y-z;end
        end
    end
    function y=product()
        y=term();
        while pos<=numel(tokens) && ismember(tokens{pos},{'*','/'})
            op=tokens{pos};pos=pos+1;z=term();
            if strcmp(op,'*'),y=y.*z;else,z(z==0)=NaN;y=y./z;end
        end
    end
    function y=term()
        assert(pos<=numel(tokens),'缺少参数。')
        tok=tokens{pos};pos=pos+1;
        if strcmp(tok,'-'),y=-term();return;end
        if strcmp(tok,'+'),y=term();return;end
        if ismember(tok,{'mean','abs','('})
            if ~strcmp(tok,'('),consume('(');end
            y=expressionValue();consume(')');
            if strcmp(tok,'mean'),y=mean(y(isfinite(y)));elseif strcmp(tok,'abs'),y=abs(y);end
        elseif ismember(tok,q.Properties.VariableNames) && isnumeric(q.(tok))
            y=double(q.(tok));y(q.Status~="ok")=NaN;
        else
            y=str2double(tok);assert(isfinite(y),'无效参数 %s',tok)
        end
    end
    function consume(token)
        assert(pos<=numel(tokens) && strcmp(tokens{pos},token),'括号不匹配。');pos=pos+1;
    end
end
