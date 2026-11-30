///|
fn main {
  let args = @env.args()
  if args.length() < 3 {
    println("Pass one JSON argument. See examples/mixed.json and run.sh.")
    return
  }
  println(@lib.run_json(args[2]))
}
