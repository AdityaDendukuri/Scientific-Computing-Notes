-- Sets a whole book as one PDF from its index.md: "# Part" headings, part
-- introductions, and the numbered chapter lists, each chapter in place.
-- A format supplies its look in a "pdf" table; see style/*/render.lua.
local function raw(s) return pandoc.RawInline("latex", s) end
local function text_like(b) return b and (b.t == "Para" or b.t == "Plain") end

local function tabular(t)
  local s = pandoc.utils.to_simple_table(t)
  local a = { AlignLeft = "l", AlignRight = "r", AlignCenter = "c", AlignDefault = "l" }
  local spec = ""
  for _, x in ipairs(s.aligns) do spec = spec .. a[x] end
  local o = pandoc.Inlines({ raw("\\begin{center}\n\\begin{tabular}{" .. spec .. "}\n") })
  local function row(r, last)
    for i, c in ipairs(r) do
      if i > 1 then o:insert(raw(" & ")) end
      o:extend(pandoc.utils.blocks_to_inlines(c))
    end
    o:insert(raw(last and "\n" or " \\\\\n"))
  end
  row(s.headers); o:insert(raw("\\hline\n"))
  for i, r in ipairs(s.rows) do row(r, i == #s.rows) end
  o:insert(raw("\\end{tabular}\n\\end{center}"))
  return pandoc.Plain(o)
end

local function figure(f)
  local src
  f:walk({ Image = function(i) src = i.src end })
  return pandoc.Para(pandoc.Inlines({ raw("\\codeFigure{" .. src:gsub("%.png$", "") .. "}{") })
    .. pandoc.utils.blocks_to_inlines(f.caption.long) .. { raw("}") })
end

-- Displays, labelled equations, and links between chapters
local function inl(xs, pdf)
  local o, i = pandoc.Inlines({}), 1
  while i <= #xs do
    local x = xs[i]
    if x.t == "Math" and x.mathtype == "DisplayMath" then
      local j = i + 1
      while xs[j] and (xs[j].t == "Space" or xs[j].t == "SoftBreak") do j = j + 1 end
      local id = xs[j] and xs[j].t == "Str" and xs[j].text:match("^{#(eq%-[%w%-]+)}$")
      local env = id and "align" or "align*"
      local body = x.text:match("^%s*\\begin{align%*?}(.*)\\end{align%*?}%s*$") or x.text
      o:insert(raw("\n\\begin{" .. env .. "}" .. (id and "\\label{" .. id .. "}" or "") .. "\n"
        .. body:gsub("^%s+", ""):gsub("%s+$", "") .. "\n\\end{" .. env .. "}\n"))
      if id then i = j end
    elseif x.t == "Link" and x.target:match("%.md") or x.t == "Link" and x.target:match("^#") then
      local id = x.target:match("#(.+)$") or "ch-" .. x.target:match("([^/]+)%.md")
      o:insert(raw("Section~\\ref{" .. id .. "}"))
    elseif x.t == "Cite" and x.citations[1].id:match("^eq%-") then
      o:insert(raw("\\eqref{" .. x.citations[1].id .. "}"))
    elseif x.t == "Cite" and pdf.natbib and #x.citations > 1 and x.citations[1].mode == "AuthorInText" then
      o:insert(raw("\\citet{" .. table.concat(x.citations:map(function(c) return c.id end), ",") .. "}"))
    else o:insert(x) end
    i = i + 1
  end
  -- "(Title)" and "Title." run-ins get a wider space
  for k = 1, math.min(#o - 1, 2) do
    if o[k].t == "Strong" and o[k + 1].t == "Space" and pandoc.utils.stringify(o[k]):match("[.)]$") then o[k + 1] = raw("\\enspace ") end
  end
  return o
end

local function glossary(list)
  local o = pandoc.Blocks({})
  for _, item in ipairs(list.content) do
    local l = #item == 1 and text_like(item[1]) and #item[1].content == 1 and item[1].content[1]
    local id = l and l.t == "Link" and l.target:match("#(def%-.+)$")
    if not id then return nil end
    o:insert(pandoc.Para(pandoc.Inlines({ raw("\\glossaryEntry{") }) .. l.content .. { raw("}{" .. id .. "}") }))
  end
  return o
end

local function file(name)
  local f = assert(io.open(pandoc.path.join({ quarto.project.directory, "style", name })))
  local s = f:read("a"); f:close(); return s
end

local function wrap(open, title, close)
  return pandoc.Plain(pandoc.Inlines({ raw(open) }) .. title .. { raw(close) })
end

return function(doc, b, pdf)
  local out, at = pandoc.Blocks({}), 0
  local function set(blocks)
    blocks = blocks:walk({ BulletList = glossary })
    blocks = blocks:walk({ Inlines = function(xs) return inl(xs, pdf) end, Table = tabular, Figure = figure, CodeBlock = pdf.code })
    return pdf.finish(blocks)
  end
  for _, x in ipairs(doc.blocks) do
    if x.t == "Header" then
      out:insert(wrap("\\" .. pdf.part .. "{", x.content, "}"))
    elseif x.t == "OrderedList" then
      for _ = 1, #x.content do
        at = at + 1
        local e = b.entries[at]
        local d = b.read(e)
        out:insert(wrap("\\" .. pdf.chapter .. "{", d.meta.title, "}\\label{ch-" .. e.file:gsub("%.md$", "") .. "}"))
        out:extend(set(d.blocks))
      end
    elseif at == 0 and x.t == "Para" and x.content[1].t == "Link" then   -- unnumbered front matter
      local d = b.read({ file = x.content[1].target })
      local t = pandoc.utils.stringify(d.meta.title)
      out:insert(pandoc.RawBlock("latex", "\\clearpage\\phantomsection\\addcontentsline{toc}{section}{" .. t .. "}\\section*{" .. t .. "}"))
      out:extend(set(d.blocks)); out:insert(pandoc.RawBlock("latex", "\\newpage"))
    else out:extend(set(pandoc.Blocks({ x }))) end
  end
  if not pdf.natbib then out:insert(pandoc.RawBlock("latex", pdf.references)); out:insert(pandoc.Div({}, { id = "refs" })) end
  doc.blocks = out
  local pre = {}
  for i, name in ipairs(pdf.preamble) do pre[i] = file(name) end
  doc.meta.preamble = pandoc.MetaBlocks({ pandoc.RawBlock("latex", table.concat(pre, "\n")) })
  return doc
end
