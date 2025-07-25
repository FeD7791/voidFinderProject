import os

def find_todos(root_dir="/home/jorgefederico/vftk/voidFinderProject/voidfindertk"):
    todos = []
    for root, _, files in os.walk(root_dir):
        for file in files:
            if file.endswith(".py"):
                path = os.path.join(root, file)
                with open(path, "r", encoding="utf-8") as f:
                    for i, line in enumerate(f, start=1):
                        if "# TODO" in line:
                            todos.append((path, i, line.strip()))
    return todos

for path, lineno, line in find_todos():
    print(f"{path}:{lineno}: {line}")