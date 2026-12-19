-- Theorem-like environments: one markdown syntax, shared by every format.
--
--   ::: {#thm-lu name="LU factorization"}    numbered, cite with @thm-lu
--   ::: theorem                              numbered, no reference
--   ::: {.proof of="thm-lu"}                 "Proof of Theorem 1.1."
--   ::: {.exercise .derive}                  exercise with a role
--
-- This file knows the syntax, the numbers and the references. How a block looks
-- is up to style/<notes-format>/render.lua (notes-format is set in _quarto-*.yml).
local envs = {
  theorem     = { label = "Theorem",     id = "thm", counter = "thm", style = "plain" },
  lemma       = { label = "Lemma",       id = "lem", counter = "thm", style = "plain" },
  corollary   = { label = "Corollary",   id = "cor", counter = "thm", style = "plain" },
  proposition = { label = "Proposition", id = "prp", counter = "thm", style = "plain" },
  conjecture  = { label = "Conjecture",  id = "cnj", counter = "thm", style = "plain" },
  claim       = { label = "Claim",       id = "clm", counter = "thm", style = "plain" },
  definition  = { label = "Definition",  id = "def", counter = "def", style = "plain" },
  assumption  = { label = "Assumption",  id = "asm", counter = "asm", style = "plain" },
  remark      = { label = "Remark",      id = "rem", counter = "rem", style = "remark" },
  exercise    = { label = "Exercise",    id = "exr", counter = "exr", style = "remark" },
  trail       = { label = "Trail",       id = "trl", counter = "exr", style = "remark" },
  example     = { label = "Example",     id = "exm", style = "remark" },
  solution    = { label = "Solution",    id = "sol", style = "remark" },
  proof       = { label = "Proof",       id = "prf", style = "remark", qed = true },
  proofmap    = { label = "Proof map",   id = "map", style = "remark" },
  route       = { label = "Route",       id = "rte", style = "remark" },
  reading     = { label = "Further reading", id = "rdg", style = "remark" },
}
local roles = { check = "Check", derive = "Derive", compute = "Compute", explore = "Explore" }

local by_id = { prop = envs.proposition }
for kind, e in pairs(envs) do by_id[e.id], e.kind = e, kind end

local style                                     -- the format's render.lua
local dir = pandoc.path.directory(quarto.doc.input_file)
local this = pandoc.path.filename(quarto.doc.input_file)

local function read(path)
  local f = io.open(path)
  if not f then return end
  local s = f:read("a"); f:close()
  return s
end
local function copy(t) local c = {}; for k, v in pairs(t) do c[k] = v end; return c end

local function env_of(div)
  local prefix = div.identifier:match("^(%a+)%-")
  if prefix and by_id[prefix] then return by_id[prefix] end
  for _, c in ipairs(div.classes) do
    if envs[c] then return envs[c] end
  end
end

-- A folder is a book if its index lists "9. [Title](lu.md)" under "# Part" headings.
local book, entry = {}, {}
do
  local part, k = 0, 0
  for line in (read(pandoc.path.join({ dir, "index.md" })) or ""):gmatch("[^\n]+") do
    if line:match("^# ") then part, k = part + 1, 0 end
    local n, file = line:match("^(%d+)%. %[.-%]%(([^)]+%.q?md)%)%s*$")
    if n then
      k = k + 1
      local e = { file = file, chapter = tonumber(n), part = part, k = k }
      book[#book + 1], entry[file] = e, e
    end
  end
end
-- "chapter": Theorem 9.1 is in chapter 9. "part": Theorem 2.1 is in part 2.
local function group(e) return style.numbering == "part" and e.part or e.chapter end
local function chapter_number(e)
  return style.numbering == "part" and e.part .. "." .. e.k or tostring(e.chapter)
end

-- Numbers of every environment in the folder, and the counts each chapter starts from.
local index, start
local function scan()
  if index then return end
  index, start = {}, {}
  local files, last, n = {}, nil, {}
  for _, e in ipairs(book) do files[#files + 1] = e.file end
  for _, f in ipairs(pandoc.system.list_directory(dir)) do
    if f:match("%.q?md$") and not entry[f] then files[#files + 1] = f end
  end
  for _, file in ipairs(files) do
    local e = entry[file]
    local sec = e and group(e) or 0
    if not e or sec ~= last then n = {} end
    last, start[file] = e and sec, copy(n)
    local fenced = false
    for line in (read(pandoc.path.join({ dir, file })) or ""):gmatch("[^\n]+") do
      if line:match("^%s*```") then fenced = not fenced end
      local attr = not fenced and (line:match("^%s*:::+%s*{(.*)}") or line:match("^%s*:::+%s*(%a+)%s*$"))
      if attr then
        local id, classes = attr:match("^#([%w_%-]+)") or "", {}
        for c in (attr:gsub('".-"', "")):gmatch("%.(%a+)") do classes[#classes + 1] = c end
        if attr:match("^%a+$") then classes[1] = attr end
        local env = env_of({ identifier = id, classes = classes })
        if env then
          local number
          if env.counter then
            n[env.counter] = (n[env.counter] or 0) + 1
            number = (sec > 0 and sec .. "." or "") .. n[env.counter]
          end
          if id ~= "" then index[id] = { env = env, number = number, file = file } end
        end
      elseif not fenced and not e and line:match("^# ") and not line:match("%.unnumbered") then
        sec, n = sec + 1, {}
      end
    end
  end
end

-- ---------- one page ----------
local section, counts, heads, refs, current = 0, {}, { 0, 0 }, {}, nil

local function inlines(text)
  return pandoc.utils.blocks_to_inlines(pandoc.read(text, "markdown").blocks)
end

local process
local function build(div, env)
  local e = { env = env, id = div.identifier, of = div.attributes.of, blocks = div.content }
  e.name = div.attributes.name and inlines(div.attributes.name)
  if not e.name and e.blocks[1] and e.blocks[1].t == "Header" then
    e.name = e.blocks[1].content
    e.blocks:remove(1)
  end
  for class, text in pairs(roles) do
    if div.classes:includes(class) then e.role = text end
  end
  if env.counter then
    counts[env.counter] = (counts[env.counter] or 0) + 1
    e.number = (section > 0 and section .. "." or "") .. counts[env.counter]
  end
  if e.id ~= "" then refs[e.id] = { env = env, number = e.number, file = current } end
  e.blocks = process(e.blocks, false)
  return style.env(e)
end

process = function(blocks, top)
  local out = pandoc.Blocks({})
  for _, b in ipairs(blocks) do
    if b.t == "Header" and top and entry[current] then
      if b.level <= 2 and not b.classes:includes("unnumbered") then
        heads[b.level] = heads[b.level] + 1
        if b.level == 1 then heads[2] = 0 end
        b = style.heading(b, chapter_number(entry[current]) .. "." .. heads[1] .. (b.level == 2 and "." .. heads[2] or ""))
      end
    elseif b.t == "Header" and top and b.level == 1 and not b.classes:includes("unnumbered") then
      section, counts = section + 1, {}
    elseif b.t == "Div" then
      local env = env_of(b)
      if env then b = build(b, env) else b.content = process(b.content, top) end
    elseif b.t == "BlockQuote" then
      b.content = process(b.content, false)
    elseif b.t == "BulletList" or b.t == "OrderedList" then
      local items = b.content
      for i, item in ipairs(items) do items[i] = process(item, false) end
      b.content = items
    end
    if pandoc.utils.type(b) == "Blocks" then out:extend(b) else out:insert(b) end
  end
  return out
end

local function link(id, bare)
  if not refs[id] then scan() end
  local r = refs[id] or index[id]
  return r and style.ref(id, r, bare, r.file ~= current and r.file or "")
end

local cite
cite = function(c)
  local first = c.citations[1]
  local l = link(first.id, first.mode == "SuppressAuthor" or #first.prefix > 0)
  if not l then return nil end                  -- a paper: leave it to Quarto
  local out = pandoc.Inlines({})
  if #first.prefix > 0 then out:extend(first.prefix); out:insert(pandoc.Str("\u{a0}")) end
  out:insert(l)
  out:extend(first.suffix)
  if #c.citations > 1 then                      -- [@thm-x; @thm-y], @thm-x [@paper]
    local rest = pandoc.List({})
    for i = 2, #c.citations do rest:insert(c.citations[i]) end
    rest = pandoc.Cite({}, rest)
    local more = cite(rest)
    if more then out:insert(pandoc.Str(",")) end
    out:insert(pandoc.Space())
    out:extend(more or { rest })
  end
  return out
end

local function page(blocks, file)
  current, refs, heads = file, {}, { 0, 0 }
  section, counts = 0, {}
  if entry[file] then
    scan()
    section, counts = group(entry[file]), copy(start[file])
  end
  return process(blocks, true):walk({
    Cite = cite,
    Span = function(s)
      if not s.classes:includes("env-of") then return end
      local l = link(s.attributes.of)
      if not l then
        quarto.log.warning('proof of="' .. s.attributes.of .. '": no environment has that id')
        l = pandoc.Str("?" .. s.attributes.of)
      end
      return pandoc.Span({ pandoc.Space(), pandoc.Str("of"), pandoc.Space(), l }, { class = "env-label" })
    end,
  })
end

function Pandoc(doc)
  local name = doc.meta["notes-format"] and pandoc.utils.stringify(doc.meta["notes-format"]) or "siam"
  style = dofile(pandoc.path.join({ quarto.project.directory, "style", name, "render.lua" }))
  if FORMAT:match("latex") then
    return style.book(doc, { entries = book, read = function(e)
      local d = pandoc.read(read(pandoc.path.join({ dir, e.file })), "markdown")
      d.blocks = page(d.blocks, e.file)
      return d
    end, page = page })
  end
  if entry[this] then
    doc.meta.title = pandoc.Inlines({ pandoc.Str(chapter_number(entry[this]) .. style.title_sep), pandoc.Space() }) .. doc.meta.title
  end
  doc.blocks = page(doc.blocks, this)
  if this == "index.md" and #book > 0 and style.contents then
    local numbers = {}
    for i, e in ipairs(book) do numbers[i] = chapter_number(e) end
    doc.blocks = style.contents(doc.blocks, numbers)
  end
  return doc
end
