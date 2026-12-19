-- Makes the macros in macros.tex available to KaTeX on every page, and fills
-- a "::: macro-list" div with a rendered list of them.
local path = pandoc.path.join({ pandoc.path.directory(PANDOC_SCRIPT_FILE or ""), "macros.tex" })
if quarto and quarto.project.directory then
  path = pandoc.path.join({ quarto.project.directory, "style", "macros.tex" })
end

local function parse_line(line)
  local star, name, rest = line:match("^\\DeclareMathOperator(%*?){\\(%a+)}(.*)$")
  if name then
    local body = rest:match("^%b{}")
    if not body then return end
    return { name = name, args = 0, rest = rest:sub(#body + 1),
      body = "{\\operatorname" .. star .. body .. "}" }
  end
  for _, cmd in ipairs({ "newcommand", "renewcommand", "providecommand" }) do
    name, rest = line:match("^\\" .. cmd .. "{\\(%a+)}(.*)$")
    if name then
      local n, after = rest:match("^%[(%d)%](.*)$")
      after = after or rest
      local body = after:match("^%b{}")
      if not body then return end
      return { name = name, args = tonumber(n or 0), body = body, rest = after:sub(#body + 1) }
    end
  end
end

local groups, defs, num = {}, {}, 0
for line in io.lines(path) do
  num = num + 1
  local title = line:match("^%%%%%s*(.+)$")
  if title then
    groups[#groups + 1] = { title = title }
  elseif line:match("%S") and not line:match("^%s*%%") then
    local m = parse_line(line)
    if m then
      m.example = m.rest:match("^%s*%%%s*(.-)%s*$")
      if not m.example then
        m.example = "\\" .. m.name
        for i = 1, m.args do m.example = m.example .. "{" .. ("abc"):sub(i, i) .. "}" end
      end
      if #groups == 0 then groups[1] = { title = "Macros" } end
      table.insert(groups[#groups], m)
      local params = ""
      for i = 1, m.args do params = params .. "#" .. i end
      defs[#defs + 1] = "\\gdef\\" .. m.name .. params .. m.body
    else
      quarto.log.warning("style/macros.tex line " .. num .. " was skipped: " .. line)
    end
  end
end

local escapes = { ["&"] = "&amp;", ["<"] = "&lt;", [">"] = "&gt;" }

function Pandoc(doc)
  -- Quarto renders all math on a page with one shared macro table, in document
  -- order, so hidden \gdefs at the top reach everything below them.
  local html = {}
  for _, d in ipairs(defs) do
    html[#html + 1] = '<span class="math inline">' .. d:gsub("[&<>]", escapes) .. "</span>"
  end
  quarto.doc.include_text("before-body",
    '<div hidden class="macros">' .. table.concat(html) .. "</div>")

  return doc:walk({
    Div = function(div)
      if not div.classes:includes("macro-list") then return end
      local out = pandoc.Blocks({})
      for _, g in ipairs(groups) do
        out:insert(pandoc.Header(2, g.title))
        local cells = pandoc.Blocks({})
        local wide = false
        for _, m in ipairs(g) do
          wide = wide or #m.example > 12
          cells:insert(pandoc.Div(pandoc.Plain({
            pandoc.Code(m.example), pandoc.Space(), pandoc.Math("InlineMath", m.example) })))
        end
        out:insert(pandoc.Div(cells, { class = wide and "macro-grid wide" or "macro-grid" }))
      end
      return out
    end,
  })
end
