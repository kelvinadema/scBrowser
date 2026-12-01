"""End-to-end check of app/password_gate.py against a running scBrowser.

    python checks/password_gate_check.py <port> <password>   # server started WITH APP_PASSWORD
    python checks/password_gate_check.py <port> --open        # server started WITHOUT it
"""

import hashlib
import hmac
import socket
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

PORT, MODE = int(sys.argv[1]), sys.argv[2]
BASE = f"http://127.0.0.1:{PORT}"
COOKIE = "scbrowser_auth"
fails = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


opener = urllib.request.build_opener(NoRedirect)


def get(path, cookie=None, data=None):
    req = urllib.request.Request(BASE + path, data=data)
    if cookie:
        req.add_header("Cookie", cookie)
    if data is not None:
        req.add_header("Content-Type", "application/x-www-form-urlencoded")
    try:
        r = opener.open(req, timeout=60)
    except urllib.error.HTTPError as e:
        r = e
    return r.status, r.headers, r.read().decode("utf-8", "replace")


def ws_status(cookie=None):
    s = socket.create_connection(("127.0.0.1", PORT), timeout=30)
    req = (f"GET /websocket/ HTTP/1.1\r\nHost: 127.0.0.1:{PORT}\r\nUpgrade: websocket\r\nConnection: Upgrade\r\n"
           "Sec-WebSocket-Key: dGhlIHNhbXBsZSBub25jZQ==\r\nSec-WebSocket-Version: 13\r\n")
    if cookie:
        req += f"Cookie: {cookie}\r\n"
    s.sendall((req + "\r\n").encode())
    line = s.recv(200).split(b"\r\n")[0].decode()
    s.close()
    return int(line.split()[1])


def is_app(body):
    return 'name="app_password"' not in body and "shiny" in body.lower()


def is_login(body):
    return 'name="app_password"' in body


if MODE == "--open":
    st, _, body = get("/")
    check("no APP_PASSWORD: app page served directly", st == 200 and is_app(body))
    check("no APP_PASSWORD: websocket upgrades", ws_status() == 101)
else:
    pw = MODE
    st, _, body = get("/")
    check("no cookie: login page, not the app", st == 200 and is_login(body) and not is_app(body))
    st, _, body = get("/assets/browser.js")
    check("no cookie: static asset withheld", is_login(body))
    check("no cookie: websocket refused", ws_status() != 101)

    t0 = time.time()
    st, h, body = get("/", data=urllib.parse.urlencode({"app_password": pw + "x"}).encode())
    check("wrong password: error shown, no cookie", "not right" in body and "Set-Cookie" not in h)
    check("wrong password: delayed >= 1 s", time.time() - t0 >= 1.0)

    st, h, body = get("/", data=urllib.parse.urlencode({"app_password": pw}).encode())
    sc = h.get("Set-Cookie", "")
    check("right password: cookie set, HttpOnly, 30 days", sc.startswith(COOKIE + "=") and "HttpOnly" in sc
          and "Max-Age=2592000" in sc)
    cookie = sc.split(";")[0]

    st, _, body = get("/", cookie=cookie)
    check("valid cookie: app page", st == 200 and is_app(body))
    st, h, body = get("/assets/browser.js", cookie=cookie)
    check("valid cookie: static asset served", "javascript" in h.get("Content-Type", "") and not is_login(body))
    check("valid cookie: websocket upgrades", ws_status(cookie) == 101)

    tampered = cookie[:-1] + ("0" if cookie[-1] != "0" else "1")
    check("tampered cookie: login page", is_login(get("/", cookie=tampered)[2]))
    key = hashlib.sha256(b"password-gate|" + pw.encode()).digest()
    exp = int(time.time()) - 10
    expired = f"{COOKIE}={exp}.{hmac.new(key, f'{COOKIE}|{exp}'.encode(), hashlib.sha256).hexdigest()}"
    check("expired (correctly signed) cookie: login page", is_login(get("/", cookie=expired)[2]))
    other = hashlib.sha256(b"password-gate|other").digest()
    exp = int(time.time()) + 1000
    foreign = f"{COOKIE}={exp}.{hmac.new(other, f'{COOKIE}|{exp}'.encode(), hashlib.sha256).hexdigest()}"
    check("cookie from an old password: login page", is_login(get("/", cookie=foreign)[2]))

print(f"\n{'ALL PASS' if not fails else f'{len(fails)} FAILED'}")
sys.exit(1 if fails else 0)
