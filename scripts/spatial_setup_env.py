"""建立任务 11 独立环境，只复用已有依赖的只读安装目录。"""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import venv

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("method", choices=["tangram", "cell2location"])
    args = parser.parse_args()
    base = Path(os.environ.get("FUSHIPROJ_BASE", str(Path.home()/"micromamba/envs/fushiproj")))
    assert Path(sys.prefix).resolve() == base.resolve(), "请用 fushiproj 主环境的 python 创建子环境"
    packages = {"tangram":["tangram-sc==1.0.4"], "cell2location":["cell2location==0.1.5","pyro-ppl==1.9.1"]}
    name = "fushiproj-tangram" if args.method == "tangram" else "fushiproj-task11"
    env = Path.home()/".venvs"/name
    python = env/"bin/python"
    if not python.exists():
        venv.EnvBuilder(with_pip=True, system_site_packages=True).create(env)
    # 禁止将新依赖装进基础环境。已有的主环境包可由 venv 读取。
    assert (env/"pyvenv.cfg").is_file()
    command = [str(python), "-m", "pip"]
    subprocess.run(command+["install", "--timeout","45","--retries","2", *packages[args.method]],check=True)
    subprocess.run(command+["check"],check=True)
    out = Path(__file__).resolve().parents[1]/"data/interim/11_local"
    out.mkdir(parents=True,exist_ok=True)
    with (out/f"environment_{args.method}.lock.txt").open("w") as fh:
        subprocess.run(command+["freeze"],stdout=fh,check=True)


if __name__ == "__main__":
    main()
