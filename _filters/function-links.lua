-- Link every mention of a library function in the text, such as `f_clone()`, to its entry in Appendix B.
-- Only names defined in R/ccw_functions.R are linked, so nothing can point to a missing entry. Headings and existing links
-- are left alone. Function names inside code blocks are linked in the browser by _includes/function-links.html.

local functions = {}
local path = pandoc.path.join({ quarto.project.directory or ".", "R", "ccw_functions.R" })
local file = io.open(path, "r")
if file == nil then
  error("function-links.lua: cannot read " .. path)
end
for line in file:lines() do
  local name = line:match("^(f_[%w_]+)%s*<%-%s*function")
  if name then functions[name] = true end
end
file:close()

local is_html = quarto.doc.is_format("html")

-- In HTML every chapter is its own page; in the PDF everything is one document.
local function target(name)
  local anchor = "#fun-" .. name
  if not is_html then return anchor end
  local input = pandoc.path.normalize(quarto.doc.input_file):gsub("\\", "/")
  if input:match("/b%-functions%.[^/]*$") then return anchor end
  if input:match("/chapters/[^/]*$") then return "b-functions.html" .. anchor end
  return "chapters/b-functions.html" .. anchor
end

return {
  {
    traverse = "topdown",
    Header = function(el) return el, false end,
    Link = function(el) return el, false end,
    Code = function(el)
      local name = el.text:match("^(f_[%w_]+)%(?%)?$")
      if name and functions[name] then
        return pandoc.Link({ el }, target(name), "", { class = "fun-link" }), false
      end
    end
  }
}
