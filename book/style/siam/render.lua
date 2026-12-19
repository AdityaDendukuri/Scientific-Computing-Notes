-- SIAM look: run-in labels, small caps for statements, italics for the rest.
local latex = FORMAT:match("latex") ~= nil
local M = { numbering = "chapter", title_sep = "." }

local function raw(s) return pandoc.RawInline("latex", s) end

local function web_env(e)
  local env, blocks = e.env, e.blocks
  local label = pandoc.Inlines({ pandoc.Str(env.label .. (e.number and "\u{a0}" .. e.number or "")) })
  local head = pandoc.Inlines({})
  -- Raw, so that Quarto's own theorem handling does not pick the id up.
  if e.id ~= "" then head:insert(pandoc.RawInline("html", '<span id="' .. e.id .. '"></span>')) end
  head:insert(pandoc.Span(label, { class = "env-label" }))
  if e.of then head:insert(pandoc.Span({}, { class = "env-of", of = e.of })) end
  if e.name then
    head:insert(pandoc.Space())
    head:insert(pandoc.Span(pandoc.Inlines({ pandoc.Str("(") }) .. e.name .. { pandoc.Str(")") }, { class = "env-name" }))
  end
  head:insert(pandoc.Span({ pandoc.Str(".") }, { class = "env-dot" }))
  head:insert(pandoc.Space())
  if e.role then head:extend({ pandoc.Strong(e.role .. "."), pandoc.Space() }) end

  if blocks[1] and (blocks[1].t == "Para" or blocks[1].t == "Plain") then
    blocks[1] = pandoc.Para(head .. blocks[1].content)
  else
    blocks:insert(1, pandoc.Para(head))
  end
  if env.qed then
    local qed, last = pandoc.Span({ pandoc.Str("□") }, { class = "qed" }), blocks[#blocks]
    local tail = last.t == "Para" and last.content[#last.content]
    if tail and not (tail.t == "Math" and tail.mathtype == "DisplayMath") then
      last.content:insert(qed)
      blocks[#blocks] = last
    else
      blocks:insert(pandoc.Para({ qed }))
    end
  end
  return pandoc.Div(blocks, { class = "env env-" .. env.style })
end

-- The environments are declared with amsthm in template.tex
local function pdf_env(e)
  local b, kind = e.blocks, e.env.kind
  local h = pandoc.Inlines({ raw("\\begin{" .. kind .. "}") })
  if e.of and kind == "proof" then h:extend({ raw("[Proof of "), pandoc.Cite({}, { pandoc.Citation(e.of, "AuthorInText") }), raw("]") }) end
  if e.name then h:extend({ raw("[{") }); h:extend(e.name); h:insert(raw("}]")) end
  if e.id ~= "" then h:insert(raw("\\label{" .. e.id .. "}")) end
  h:insert(raw("%\n"))
  if e.role then h:insert(raw("\\textbf{" .. e.role .. ".} ")) end
  if b[1] and (b[1].t == "Para" or b[1].t == "Plain") then b[1] = pandoc.Para(h .. b[1].content)
  else h:insert(raw("\\leavevmode")); b:insert(1, pandoc.Plain(h)) end
  b:insert(pandoc.RawBlock("latex", "\\end{" .. kind .. "}"))
  return pandoc.Div(b)
end

M.env = latex and pdf_env or web_env

function M.ref(id, r, bare, file)
  if latex then return raw((bare and "" or r.env.label .. "~") .. "\\ref{" .. id .. "}") end
  local text = not r.number and r.env.label or bare and r.number or r.env.label .. "\u{a0}" .. r.number
  return pandoc.Link(text, file .. "#" .. id, "", { class = "quarto-xref" })
end

function M.heading(h, number)
  if latex then
    return pandoc.Plain(pandoc.Inlines({ raw(h.level == 1 and "\\subsection{" or "\\subsubsection{") })
      .. h.content .. { raw("}" .. (h.identifier:match("^sec%-") and "\\label{" .. h.identifier .. "}" or "")) })
  end
  h.classes:insert("unnumbered")
  h.content:insert(1, pandoc.Span({ pandoc.Str(number) }, { class = "header-section-number" }))
  return h
end

-- ---------- PDF only; the rest is in style/book.lua ----------
local function code(c)
  return pandoc.RawBlock("latex", "\\begin{lstlisting}\n" .. c.text .. "\n\\end{lstlisting}")
end

-- A run-in heading needs a sentence after it; otherwise it keeps its own line
local function finish(bs)
  for i, b in ipairs(bs) do
    local f = b.t == "Plain" and b.content[1]
    if f and f.t == "RawInline" and f.text:match("^\\sub") and not (bs[i + 1] and bs[i + 1].t == "Para") then
      b.content:insert(raw("\\leavevmode\\par\\nobreak"))
    end
  end
  return bs
end

M.pdf = {
  part = "bookpart", chapter = "section", code = code, finish = finish,
  references = "\\clearpage\\phantomsection\\addcontentsline{toc}{section}{References}\\section*{References}\\markright{References}",
  preamble = { "macros.tex" },
}
local function set_book(doc, b)
  return dofile(pandoc.path.join({ quarto.project.directory, "style", "book.lua" }))(doc, b, M.pdf)
end
M.book = set_book

return M
