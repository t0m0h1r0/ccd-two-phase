"""V #1024: prints a line range of a downloaded HTML page as plain text (formulas from their alttext).  python -I yomu.py FILE FROM TO"""
import sys, re, html
t = "".join(open(sys.argv[1], encoding="utf-8").readlines()[int(sys.argv[2])-1:int(sys.argv[3])])
t = re.sub(r'<math[^>]*?alttext="([^"]*)"[^>]*>.*?</math>', lambda m: " $" + m.group(1) + "$ ", t, flags=re.S)
print(re.sub(r"\n\s*\n+", "\n", html.unescape(re.sub(r"<[^>]+>", "", t))))
