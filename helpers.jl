function first_n_entries(dict :: Dict{KT,VT}, n :: Int) where {KT,VT}
  c = 0
  ret = Dict{KT,VT}()
  for (k,v) in dict
#    println(k," - ",v)
    ret[k] = v
    c = c + 1
    if c >= n 
      break
    end
  end
  return ret
end

