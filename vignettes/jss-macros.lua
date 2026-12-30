-- LaTeX output for [R]{.proglang} and [pscl]{.pkg}, as in the JSS macros.
-- HTML output is styled by the CSS block in the vignette instead.
local macro = { proglang = "\\textsf{", pkg = "\\textbf{" }

function Span(el)
  if not FORMAT:match("latex") then return nil end
  for class, open in pairs(macro) do
    if el.classes:includes(class) then
      local out = pandoc.List({ pandoc.RawInline("latex", open) })
      out:extend(el.content)
      out:insert(pandoc.RawInline("latex", "}"))
      return out
    end
  end
end
