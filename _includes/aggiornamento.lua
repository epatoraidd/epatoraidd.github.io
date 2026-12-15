-- "Ultimo aggiornamento" in piccolo in cima a ogni pagina, con data e ora (ora italiana).
-- Data = la più recente tra la pagina (.qmd) e i suoi risultati congelati (_freeze/.../html.json):
--   file senza modifiche locali -> data dell'ultimo commit che lo ha cambiato (anche su GitHub Actions,
--   che deve fare il checkout con tutta la storia: fetch-depth 0);
--   file modificato e non ancora committato -> data di modifica del file.
-- Una pagina il cui contenuto viene da altri file (elenchi) li indica nel front matter, anche con *:
--   aggiornamento-da: ["sorgenti/*.yml", "elaborazioni/*.qmd"]
-- e la data diventa la piu' recente anche tra quei file.

local function comando(cmd)
  local p = io.popen(cmd .. " 2>/dev/null")
  if not p then return "" end
  local out = p:read("*a") or ""
  p:close()
  return (out:gsub("%s+$", ""))
end

local function q(s) return "'" .. s:gsub("'", "'\\''") .. "'" end

local function epoca(dir, f)
  local pre = "cd " .. q(dir) .. " && "
  if comando(pre .. "test -e " .. q(f) .. " && echo si") ~= "si" then return nil end
  local sporco = comando(pre .. "git status --porcelain -- " .. q(f))
  local e
  if sporco == "" then e = comando(pre .. "git log -1 --format=%ct -- " .. q(f)) end
  if not e or e == "" then e = comando(pre .. "stat -c %Y " .. q(f)) end
  return tonumber(e)
end

function Pandoc(doc)
  if not quarto.doc.is_format("html") then return doc end
  local dir = quarto.project.directory
  local file = quarto.doc.input_file
  if not dir or not file then return doc end
  local rel = file:sub(#dir + 2)
  local candidati = { rel, "_freeze/" .. rel:gsub("%.qmd$", "") .. "/execute-results/html.json" }
  local dip = doc.meta["aggiornamento-da"]
  if dip then
    if dip.t ~= "MetaList" then dip = { dip } end
    for _, g in ipairs(dip) do
      local elenco = comando("cd " .. q(dir) .. " && ls -d " .. pandoc.utils.stringify(g))
      for f in elenco:gmatch("[^\n]+") do table.insert(candidati, f) end
    end
  end
  local max
  for _, f in ipairs(candidati) do
    local e = epoca(dir, f)
    if e and (not max or e > max) then max = e end
  end
  if not max then return doc end
  local testo = comando("TZ=Europe/Rome date -d @" .. max .. " '+%d/%m/%Y, ore %H:%M'")
  if testo == "" then return doc end
  local div = pandoc.Div({ pandoc.Para({ pandoc.Str("Ultimo aggiornamento: " .. testo) }) },
                         pandoc.Attr("", { "aggiornamento" }))
  table.insert(doc.blocks, 1, div)
  return doc
end
