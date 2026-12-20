
import re
def add_checkpoints(text,number_steps,spacing=16):
    checkpoints=sorted(set([1,number_steps]+list(range(1,number_steps+1,spacing))))
    lines=text.splitlines();current=0
    for i,line in enumerate(lines):
        if line.lower().startswith("*step,"):current+=1
        if line.lower().startswith("*restart, write"):
            lines[i]="*Restart, write, frequency=999999, overlay" if current in checkpoints else "*Restart, write, frequency=0"
    assert current==number_steps
    result="\n".join(lines)+"\n"
    strip=lambda s:re.sub(r"(?im)^\*restart,\s*write.*\n","",s)
    assert strip(result)==strip(text),"Checkpoint transformation changed non-restart content."
    return result,checkpoints
