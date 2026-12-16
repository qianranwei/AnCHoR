# 创建记录时间函数
stop_watch = function() {
  start_time = stop_time = NULL
  start = function() start_time <<- Sys.time() # 全局赋值开始时间
  stop = function() {
    stop_time <<- Sys.time()
    difftime(stop_time, start_time,units = "secs") |> as.numeric()
  }
  list(start=start, stop=stop) # 返回函数列表
}
# 使用
watch = stop_watch()
