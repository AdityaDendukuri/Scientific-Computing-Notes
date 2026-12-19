-- Cornell look: colored labels in the left margin, text on the right.
-- The web colors are in cornell.css, the PDF ones in notes-api.tex.
-- The PDF is built from a book's index.md: each listed chapter is set in place.
local latex = FORMAT:match("latex") ~= nil
local M = { numbering = "part", title_sep = "" }

-- PDF macro (notes-api.tex), short name used in labels and references
local looks = {
  definition = { "addDef", "Def" }, theorem = { "addThm", "Thm" }, lemma = { "addLem", "Lem" },
  corollary = { "addCor", "Cor" }, proposition = { "addProp", "Prop" }, conjecture = { "addConj", "Conj" },
  claim = { "addClaim", "Claim" }, assumption = { "addAsm", "Asm" }, trail = { "addTrail", "Trail" },
  exercise = { "addExcr", "Ex" }, remark = { "addRemark", "Remark" }, example = { "addExmpl" },
  proof = { "addPrf" }, solution = { "addSol" }, proofmap = { "proofMap" },
  reading = { "addReading" }, route = { "routeBox" },
}
local titled = { definition = 1, theorem = 1, lemma = 1, corollary = 1, proposition = 1,
  conjecture = 1, claim = 1, assumption = 1, trail = 1 }

local function raw(s) return pandoc.RawInline("latex", s) end
local function text_like(b) return b and (b.t == "Para" or b.t == "Plain") end

local function web_env(e)
  local kind, b = e.env.kind, e.blocks
  local word = kind == "reading" and "Read" or looks[kind][2] or e.env.label
  local label = pandoc.Inlines({ pandoc.Str(word .. (e.number and "\u{a0}" .. e.number or "")) })
  -- Raw, so that Quarto's own theorem handling does not pick the id up.
  if e.id ~= "" then label:insert(1, pandoc.RawInline("html", '<span id="' .. e.id .. '"></span>')) end
  if e.of then label:insert(pandoc.Span({}, { class = "env-of", of = e.of })) end

  local lead = pandoc.Inlines({})
  local function add(x) lead:insert(pandoc.Span({ pandoc.Strong(x) }, { class = "env-lead" })); lead:insert(pandoc.Space()) end
  if kind == "reading" then add("Further reading.") end
  if e.role then add(e.role .. ".") end
  if e.name then add(pandoc.Inlines({ pandoc.Str("(") }) .. e.name .. { pandoc.Str(")") }) end
  if text_like(b[1]) then b[1] = pandoc.Para(lead .. b[1].content)
  elseif #lead > 0 then b:insert(1, pandoc.Para(lead)) end
  b:insert(1, pandoc.Div({ pandoc.Plain(label) }, { class = "env-label" }))
  return pandoc.Div(b, { class = "env env-" .. kind })
end

local function pdf_env(e)
  local b, h = e.blocks, pandoc.Inlines({ raw("\\" .. looks[e.env.kind][1] .. "{") })
  if titled[e.env.kind] then h:extend(e.name or {}); h:insert(raw("}{")) end
  if e.role then h:insert(raw("\\ex" .. e.role .. " ")) end
  if e.name and not titled[e.env.kind] then
    h:insert(raw("\\textbf{(")); h:extend(e.name); h:insert(raw(")}\\enspace "))
  end
  if text_like(b[1]) then b[1] = pandoc.Para(h .. b[1].content) else b:insert(1, pandoc.Plain(h)) end
  local tail = "}" .. (e.id ~= "" and "\\label{" .. e.id .. "}" or "")
  if text_like(b[#b]) then b[#b].content:insert(raw(tail)) else b:insert(pandoc.RawBlock("latex", tail)) end
  return pandoc.Div(b)   -- grouped, so entry_gap leaves its paragraphs alone
end

M.env = latex and pdf_env or web_env

function M.ref(id, r, bare, file)
  local word = looks[r.env.kind][2] or r.env.label
  if latex then return raw((bare and "" or word .. "~") .. "\\ref{" .. id .. "}") end
  return pandoc.Link(not r.number and word or bare and r.number or word .. "\u{a0}" .. r.number, file .. "#" .. id, "", { class = "quarto-xref" })
end

function M.heading(h, number)
  if latex then
    return pandoc.Plain(pandoc.Inlines({ raw(h.level == 1 and "\\subsubsection{" or "\\paragraph{") })
      .. h.content .. { raw("}" .. (h.identifier:match("^sec%-") and "\\label{" .. h.identifier .. "}" or "")) })
  end
  h.classes:insert("unnumbered")
  h.content:insert(1, pandoc.Span({ pandoc.Str(number) }, { class = "header-section-number" }))
  h.content:insert(2, pandoc.Space())
  return h
end

-- The contents page shows 2.3 where index.md counts chapters straight through.
function M.contents(blocks, numbers)
  local at = 0
  return blocks:walk({ OrderedList = function(l)
    for _, item in ipairs(l.content) do
      at = at + 1
      item[1].content:insert(1, pandoc.Span({ pandoc.Str(numbers[at]) }, { class = "chapter-number" }))
      item[1].content:insert(2, pandoc.Space())
    end
    return pandoc.Div({ pandoc.BulletList(l.content) }, { class = "chapters" })
  end })
end

-- ---------- PDF only; the rest is in style/book.lua ----------
local function code(c)
  if c.classes[1] ~= "julia" then return pandoc.RawBlock("latex", "\\begin{verbatim}\n" .. c.text .. "\n\\end{verbatim}") end
  local source, body = c.text:match("^# (code/%S+)\n(.*)$")
  return pandoc.RawBlock("latex", "\\par\\smallskip\\noindent\\begin{minipage}{\\linewidth}\n"
    .. (source and "{\\small Source: \\texttt{\\detokenize{" .. source .. "}}}\\par\n" or "")
    .. "\\begin{lstlisting}[style=bookcode]\n" .. (body or c.text) .. "\n\\end{lstlisting}\\end{minipage}\\par\\smallskip")
end

-- A list stays in the paragraph that introduces it, so LaTeX adds no extra gap
local function blocks(bs)
  local o = pandoc.Blocks({})
  for _, b in ipairs(bs) do
    if b.t == "OrderedList" or b.t == "BulletList" then
      local s = raw("\n" .. pandoc.write(pandoc.Pandoc({ b }), "latex", { cite_method = "natbib" }) .. "\n")
      if text_like(o[#o]) then o[#o].content:insert(s) else o:insert(pandoc.Plain({ s })) end
    else o:insert(b) end
  end
  return o
end

local function entry_gap(bs)   -- space above each plain paragraph, as \textBox had
  for _, b in ipairs(bs) do
    if b.t == "Para" then
      local f = b.content[1]
      if not (f.t == "RawInline" and f.text:match("^\\%a+{$")) then b.content:insert(1, raw("\\newentry ")) end
    end
  end
  return bs
end

M.pdf = {
  part = "section", chapter = "subsection", natbib = true, code = code,
  finish = function(bs) return entry_gap(bs:walk({ Blocks = blocks })) end,
  preamble = { "cornell/notes-api.tex", "cornell/ucsb-colors.tex", "cornell/code.tex", "macros.tex" },
}
local function set_book(doc, b)
  return dofile(pandoc.path.join({ quarto.project.directory, "style", "book.lua" }))(doc, b, M.pdf)
end
M.book = set_book

return M
