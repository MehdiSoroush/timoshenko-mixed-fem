-- Layout conventions for the report. Source equations and figures are retained.
function Math(m)
  if m.mathtype == "DisplayMath" then
    return pandoc.RawInline("latex", "\\begin{equation}\n" .. m.text .. "\n\\end{equation}")
  end
end

function Image(img)
  local source = img.src
  if string.match(source, "independent_fem_validation%.png$") then
    img.attributes.width = "64%"
  elseif string.match(source, "verified_stress_recovery%.png$") then
    img.attributes.width = "78%"
  elseif string.match(source, "beam_configuration%.png$") then
    img.attributes.width = "90%"
  else
    img.attributes.width = "90%"
  end
  return img
end
