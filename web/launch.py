"""동봉한 웹 실험실을 이 컴퓨터의 브라우저에서 연다 (Python 표준 라이브러리)."""
import functools
import http.server
import webbrowser
from pathlib import Path

if __name__ == '__main__':
    folder = Path(__file__).resolve().parent
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(folder))
    with http.server.ThreadingHTTPServer(('127.0.0.1', 0), handler) as server:
        url = 'http://127.0.0.1:{}/peptide-scan.html'.format(server.server_port)
        print('브라우저에서 열 주소:', url, flush=True)
        print('실험을 마치면 이 창에서 Ctrl+C를 누르세요.', flush=True)
        webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
