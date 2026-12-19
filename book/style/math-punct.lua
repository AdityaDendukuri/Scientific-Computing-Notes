-- "$x$." can break between the formula and the period in HTML, so move
-- punctuation that follows inline math into the formula.
function Inlines(inlines)
  for i = 1, #inlines - 1 do
    local math, str = inlines[i], inlines[i + 1]
    if math.t == "Math" and math.mathtype == "InlineMath" and str.t == "Str" then
      local punct, rest = str.text:match("^([%.,;:%)!%?]+)(.*)$")
      if punct then
        math.text = math.text .. punct:gsub(".", "{%0}")
        str.text = rest
      end
    end
  end
  return inlines
end
